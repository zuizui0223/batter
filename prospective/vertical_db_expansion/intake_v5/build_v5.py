"""Keep historical source-native counts and separate admission levels."""
import argparse,csv,sqlite3,shutil,json,pathlib,math
p=argparse.ArgumentParser();p.add_argument('base');p.add_argument('output');a=p.parse_args()
here=pathlib.Path(__file__).parent
assert pathlib.Path(a.base).resolve()!=pathlib.Path(a.output).resolve()
shutil.copyfile(a.base,a.output);c=sqlite3.connect(a.output)
def ingest(f,table,types):
    with open(here/f,encoding='utf-8') as fp: rows=list(csv.DictReader(fp))
    keys=list(rows[0]); c.execute('CREATE TABLE '+table+' ('+','.join('"'+k+'" '+types.get(k,'TEXT') for k in keys)+')')
    c.executemany('INSERT INTO '+table+' VALUES ('+','.join('?' for k in keys)+')',[tuple(r[k] if r[k]!='' else None for k in keys) for r in rows])
    return rows
sites=['P1','P2','P3']; methods=['GN','SC','TT']
k=[s+'_'+m for s in sites for m in methods]
ph=ingest('polillo1999_counts.csv','v5_polillo_source_counts',{x:'INTEGER' for x in k})
ng=ingest('nigeria2021_counts.csv','v5_nigeria_source_counts',{x:'INTEGER' for x in ['harp','ground','canopy']})
traits=ingest('nigeria2021_net_taxa_traits.csv','v5_nigeria_net_taxa_traits',{'forearm_mm':'REAL','forearm_n':'INTEGER'})
audit=ingest('source_audit.csv','v5_source_audit',{})
assert len(ph)==19 and len(ng)==36
assert [sum(int(r[x]) for r in ph) for x in k]==[77,29,32,20,27,8,17,35,31]
ng_totals=[sum(int(r[x]) for r in ng) for x in ['harp','ground','canopy']]
assert ng_totals==[1065,16,61] # source printed subtotal 15 ground; do not repair
assert len(traits)==sum(int(r['ground'])+int(r['canopy'])>0 for r in ng)
src='https://www.conservationleadershipprogramme.org/wp-content/uploads/2024/12/000599_Philippines_FR_Polillo-Island.pdf'
c.execute('''CREATE TABLE v5_polillo_native (landscape_id TEXT, site_id TEXT, habitat TEXT, taxon_original TEXT, method TEXT, count INTEGER, effort REAL, effort_unit TEXT, source_url TEXT, source_locator TEXT)''')
hab={'P1':'agriculture','P2':'secondary_forest','P3':'primary_forest'}
eff={'P1':[72,32,12],'P2':[64,32,8],'P3':[64,32,12]}
for r in ph:
    for s in sites:
        for j,m in enumerate(methods):
            c.execute('INSERT INTO v5_polillo_native VALUES (?,?,?,?,?,?,?,?,?,?)',('Polillo_Sibulan',s,hab[s],r['taxon_original'],m,int(r[s+'_'+m]),eff[s][j],'standardized_6m_12h_net_night' if m!='TT' else 'tunnel_trap_hour',src,'Tables 4-5 pp118'))
cols=[r[1] for r in c.execute('pragma table_info(binary_observations)')]
c.execute('CREATE TABLE v5_polillo_binary AS SELECT * FROM binary_observations WHERE 0')
for s in ['P2','P3']:
    for r in ph:
        key=r['taxon_original'].lower().replace(' ','_')
        if sum(int(r[s+'_'+m]) for m in ['GN','SC'])==0: continue
        for j,(m,layer) in enumerate([('GN','lower'),('SC','upper')]):
            d=dict(pair_id='Polillo_Sibulan|capture|'+s+'|'+key,campaign_id='Alviola1999_Sibulan',landscape_id='Polillo_Sibulan',forest='Sibulan Watershed',condition=hab[s],method='capture',layer=layer,taxon_original=r['taxon_original'],taxon_key=key,taxon_resolution='historical_label_pending_mapping',count=int(r[s+'_'+m]),count_status='source_site_table_reconciled',effort_upper_lower_ratio=.5,native_height_note='GN 0-3m; SC placement 5-10m, natural gaps; two stacked 12m nets',effort_note=f'{eff[s][j]} standardized 6m 12h net-nights; original net height/area not resolved',unit_note='net captures; tunnel traps excluded',source_url=src,source_locator='Tables 4-6 pp118-119',role='retrospective_landscape_validation',rights='source factual transcription; redistribution license not verified',taxonomy_gate='historical_label_retained_current_mapping_pending',primary_admission='landscape_retrospective_only',effort_source_url=src,prior_analysis_exposure='not_established_new_source_search_no_match_in_working_db',independent_holdout_eligible='false',capture_count_type='capture_events',view_id='v5_retrospective_binary',source_origin='Alviola Polillo project 1999 final report 2000',effort_quality='reported_standardized_net_night_ratio_only',count_unit='capture_record',analysis_gate='paired_habitat_scale_not_matched_microhabitats; pooled_source_total_discrepancy; no GEDI')
            c.execute('INSERT INTO v5_polillo_binary VALUES ('+','.join('?' for _ in cols)+')',[d.get(x) for x in cols])
c.execute('CREATE VIEW v5_retrospective_binary AS SELECT * FROM v4_retrospective_binary UNION ALL SELECT * FROM v5_polillo_binary')
base=c.execute('select count(*),count(distinct pair_id),count(distinct landscape_id) from v4_retrospective_binary').fetchone()
new=c.execute('select count(*),count(distinct pair_id),count(distinct landscape_id) from v5_retrospective_binary').fetchone()
assert base==(1474,737,29) and new==(1500,750,30),(base,new)
assert c.execute('select sum(count) from v5_polillo_binary').fetchone()[0]==99
assert c.execute('select count(*) from v5_polillo_native').fetchone()[0]==171
assert c.execute('select count(*) from v5_polillo_binary where independent_holdout_eligible!="false"').fetchone()[0]==0
# descriptive cross-habitat conditional transfer. Four source Pteropodidae recorded
# in both P2 and P3 mist-net panels. This is not independent landscape validation.
shared=[r for r in ph[:5] if all(int(r[s+'_GN'])+int(r[s+'_SC'])>0 for s in ['P2','P3'])]
assert len(shared)==4
transfer=[]
for donor,target in [('P2','P3'),('P3','P2')]:
    # nominal efforts 64 & 32; use ground-equivalent counts [L,2U].
    def mass(s): return [[int(r[s+'_GN']),2*int(r[s+'_SC'])] for r in shared]
    D=mass(donor);T=mass(target)
    den=sum(sum(v) for v in D);w=[sum(v)/den for v in D]
    q=[(u+.5)/(l+u+1) for l,u in D] # regularized q for descriptive historical transfer only
    yden=sum(sum(v) for v in T);Y=[[l/yden,u/yden] for l,u in T]
    for model,Q in [('donor_vertical',q),('neutral_vertical',[.5]*len(q))]:
        pred=[[v*(1-z),v*z] for v,z in zip(w,Q)]
        tv=.5*sum(abs(a-b) for m,n in zip(pred,Y) for a,b in zip(m,n))
        transfer.append({'donor':donor,'target':target,'model':model,'joint_tv':tv})
c.commit();assert c.execute('pragma integrity_check').fetchone()[0]=='ok'
res={'base_cells_pairs_landscapes':base,'retrospective_cells_pairs_landscapes':new,'new_independent_holdouts':0,'polillo_native_rows':171,'polillo_table_4_5_net_captures':205,'polillo_published_pooled_net_captures':220,'polillo_pooled_ground_discrepancy':15,'polillo_forest_net_captures':99,'polillo_forest_panel_counts':{'P2':[20,27],'P3':[17,35]},'polillo_forest_panels':2,'polillo_independent_landscapes':1,'nigeria_table_rows':36,'nigeria_table_net_positive_taxa':16,'nigeria_table_sums':ng_totals,'nigeria_printed_totals':[1065,15,61],'nigeria_quarantined':True,'polillo_shared_fruit_taxa':len(shared),'polillo_transfer_shared_fruit':transfer,'integrity':'ok'}
print(json.dumps(res,indent=2))
