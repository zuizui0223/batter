"""Append source-native evidence and nested site panels; never promote automatically."""
import csv,sqlite3,sys,pathlib,shutil,json,collections,hashlib
root=pathlib.Path(__file__).parent
base,out,raw=map(pathlib.Path,sys.argv[1:4])
assert base.resolve()!=out.resolve()
shutil.copy2(base,out)
taxa=['Molossus molossus','Tadarida brasiliensis','Pteronotus davyi','Eptesicus guadeloupensis','Myotis dominicensis','Brachyphylla cavernarum','Monophyllus plethodon','Ardops nichollsi','Artibeus sp.','Chiroderma improvisum','Sturnira thomasi']
# Upper / lower, literal marks in table 9. Not counts; blank=not detected.
sites=[
('Malendure-SD','0125','0145678',8),
('Monts Caraïbes','012458','0158',6),
('Malendure-M','01457','015',5),
('Morne Mazeau','01245789','0145',8),
('Moreau-O','01245678','01456',8),
('Grand-Étang','014578a','014578a',7),
('Piolet','01258','0145',6),
('Moreau-Ma','01245678','0125678',8),
('Duclos','0123578','0125',7)]
src='https://www.plume-de-naturalistes.fr/wp-content/uploads/2025/01/03_GERVAINJOURDAN_2025-01_Chiropteres-entomofaune-canopee-sous-bois-tropical_Plume9_105-198.pdf'
sha='6922f3e0b172f6188fa9a883454a785fc9f5968565613d6368b13c2cbe16e132'
assert hashlib.sha256((raw/'guadeloupe.pdf').read_bytes()).hexdigest()==sha
assert hashlib.sha256((raw/'philippines.zip').read_bytes()).hexdigest()=='4fc9c4f8d65db8271722cbe9c506fd92eff56f2845f087705dd344bfbdb1f468'
gate=[
('Guadeloupe','Gervain_Jourdan_2025',9,'source_verified_detection_only','presence by stratum; no exact site×taxon activity; possible Eptesicus identification; one island'),
('Philippines','Fidelino_et_al',10,'source_verified_pooled','source archive lacks stratum; already represented in v12; terrain elevation is not net height'),
('Cevennes','2021_89660',42,'supplement_retrieval_failed','21 paired blocks in 3 massifs; missing workbook; different detector models by layer'),
('Limousin','Barataud_Giosa_2020',44,'source_verified_pooled','species×layer counts pooled across sites; already v22'),
('Apennines','Cistrone_2026',20,'existing_nested_exact_passes','20 plots with paired layer pass counts; no actual effort/height in native matrix; not independent landscapes'),
('BDFFP','Yoh_et_al',164,'metadata_only','points in existing landscape; raw files pending; not independent landscapes'),
('Bundjalung','Baker',24,'published_aggregate','within one park; no exact plot×taxon×layer data acquired'),
('Panama_BioTIME','study_515',17,'existing_horizontal_only','site-date sample ID lacks height'),
('Roemer','Roemer_2017',11,'raw_unlocated','forest clearings; raw archive unlocated')]
with sqlite3.connect(out) as c:
 assert c.execute("select count(distinct landscape_id) from int_default_frame_v9 where tier='A'").fetchone()[0]==31
 c.execute('create table int_guadeloupe_detection_v23 (site text,layer text,taxon_original text,detected integer,taxon_certainty text,source_url text,sha256 text,locator text,primary key(site,layer,taxon_original))')
 for site,up,lo,total in sites:
  U,L=[set(int(i,16) for i in s) for s in (up,lo)]
  assert len(U|L)==total
  for layer,S in [('upper',U),('lower',L)]:
   for i,taxon in enumerate(taxa):
    certainty='possible_or_probable' if i==3 else 'unresolved_genus' if i==8 else 'as_published'
    c.execute('insert into int_guadeloupe_detection_v23 values(?,?,?,?,?,?,?,?)',(site,layer,taxon,int(i in S),certainty,src,sha,'Table 9 printed p132; Table 8 taxon codes'))
 c.execute('create table int_guadeloupe_total_audit_v23 (layer text,taxon text,cell_sum integer,printed_total integer)')
 for layer,expected in [('upper',[9,9,7,1,6,9,2,6,6,1,1]),('lower',[9,9,2,0,6,9,3,3,4,0,1])]:
  for t,v in zip(taxa,expected):
   observed=c.execute('select sum(detected) from int_guadeloupe_detection_v23 where layer=? and taxon_original=?',(layer,t)).fetchone()[0]
   c.execute('insert into int_guadeloupe_total_audit_v23 values(?,?,?,?)',(layer,t,observed,v))
 assert c.execute('select layer,taxon,cell_sum,printed_total from int_guadeloupe_total_audit_v23 where cell_sum!=printed_total').fetchall()==[('upper','Artibeus sp.',7,6),('lower','Myotis dominicensis',5,6)]
 assert [c.execute('select count(distinct site) from int_guadeloupe_detection_v23 where detected=1 and taxon_original=?',(t,)).fetchone()[0] for t in taxa]==[9,9,7,1,8,9,3,7,8,1,1]
 c.execute('create table int_multiforest_candidate_v23 (landscape text,study text,nominal_sites integer,status text,gate_reason text)')
 c.executemany('insert into int_multiforest_candidate_v23 values(?,?,?,?,?)',gate)
 c.execute('create table int_multiforest_panel_v23 (landscape text,site text,study text,endpoint text,positive_taxa integer,positive_layers integer,eligible_exploratory integer,note text)')
 for plot,nt,nl in c.execute('select plot,count(distinct case when count>0 then taxon_original end),count(distinct case when count>0 then layer end) from exp_cistrone_bat_native group by plot').fetchall():
  c.execute('insert into int_multiforest_panel_v23 values(?,?,?,?,?,?,?,?)',('Apennines',plot,'Cistrone_2026','native_acoustic_count',nt,nl,int(nt>=5 and nl==2),'nested; nominal 2 nights; actual effort unavailable'))
 for site,_,_,nt in sites:
  c.execute('insert into int_multiforest_panel_v23 values(?,?,?,?,?,?,?,?)',('Guadeloupe',site,'Gervain_Jourdan_2025','detection_only',nt,2,1,'nested; not abundance or effort-corrected activity'))
 c.execute('create table int_source_retrieval_v23 (source text primary key,receipt_json text)')
 for r in json.loads((raw/'retrieval.json').read_text()):c.execute('insert into int_source_retrieval_v23 values(?,?)',(r['source'],json.dumps(r,ensure_ascii=False)))
 # Preserve entire source-native DwC record while flagging overlap/no vertical field.
 with (raw/'philippines_0.txt').open() as f:
  rows=list(csv.DictReader(f,delimiter='\t'))
 assert len(rows)==190
 c.execute('create table int_philippines_source_native_v23 (occurrence_id text primary key,source_record_json text,vertical_eligible integer,existing_v12 integer)')
 for row in rows:
  exists=c.execute('select exists(select 1 from int_bulk_gbif_regional_occurrence_v12 where occurrenceID=?)',(row['occurrenceID'],)).fetchone()[0]
  c.execute('insert into int_philippines_source_native_v23 values(?,?,0,?)',(row['occurrenceID'],json.dumps(row,ensure_ascii=False),exists))
 result={'tier_A':31,'target':50,'shortfall':19,'site_detection_cells':198,'guadeloupe_sites':9,'apennines_native_cells':c.execute('select count(*) from exp_cistrone_bat_native').fetchone()[0],'apennines_eligible_exploratory_sites':c.execute("select sum(eligible_exploratory) from int_multiforest_panel_v23 where landscape='Apennines'").fetchone()[0],'philippines_native_rows':len(rows),'philippines_v12_exact_occurrenceID_matches':c.execute('select sum(existing_v12) from int_philippines_source_native_v23').fetchone()[0],'candidate_studies':len(gate),'integrity':c.execute('pragma integrity_check').fetchone()[0],'tables':c.execute("select count(*) from sqlite_master where type='table'").fetchone()[0]}
 assert result['integrity']=='ok'
 print(json.dumps(result,indent=2))
(root/'result_v23.json').write_text(json.dumps(result,indent=2)+'\n')
