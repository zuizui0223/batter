"""Hierarchical validation frames. Append only; no landscape inflation."""
import sqlite3,sys,pathlib,shutil,json,collections,itertools,statistics,math
base,out=map(pathlib.Path,sys.argv[1:3]);assert base.resolve()!=out.resolve()
out.parent.mkdir(parents=True,exist_ok=True);shutil.copy2(base,out)
c=sqlite3.connect(out); c.row_factory=sqlite3.Row
c.executescript("""
create table int_validation_landscape_v24(landscape text primary key, status text, exposure text);
create table int_validation_panel_v24(panel_key text primary key,landscape text,study_block text,site_key text,context text,unit_type text,endpoint text,status text,effort_basis text,temporal_support text,source_id text,notes text);
create table int_validation_cell_v24(panel_key text,layer_rel real,taxon_original text,concept_key text,value real,effort real,effort_unit text,unit text,source_id text,source_rows integer,primary key(panel_key,layer_rel,taxon_original));
create table int_validation_site_holdout_v24(panel_key text,site_key text,landscape text,model text,n_training_sites integer,n_species integer,bray_curtis real,vertical_share_mae real,primary key(panel_key,model));
""")
c.execute("insert into int_validation_landscape_v24 select distinct landscape_id,'A-landscape','retrospective development exposure' from int_default_frame_v9 where tier='A'")
assert c.execute('select count(*) from int_validation_landscape_v24').fetchone()[0]==31
def registry(land,study,site,ctx,kind,endpoint,status,eff,time,source,note):
 key='|'.join((land,site,ctx,endpoint))
 c.execute('insert into int_validation_panel_v24 values(?,?,?,?,?,?,?,?,?,?,?,?)',(key,land,study,site,ctx,kind,endpoint,status,eff,time,source,note));return key
def cells(key,rs,unit,eff_override=None):
 # Group only additive rows from the same representation, e.g. matching nights.
 d=collections.defaultdict(list)
 for r in rs:d[(r['layer_rel'],r['taxon_original'])].append(r)
 for (z,t),rr in d.items():
  assert z is not None and all(r['count'] is not None and r['count']>=0 for r in rr)
  concept={r['concept_key'] for r in rr};assert len(concept)==1
  e=eff_override if eff_override is not None else rr[0]['effort']
  if eff_override is None:assert len(rr)==1
  eunit='matched_detector_nights' if eff_override is not None else rr[0]['effort_unit']
  c.execute('insert into int_validation_cell_v24 values(?,?,?,?,?,?,?,?,?,?)',(key,z,t,concept.pop(),sum(r['count'] for r in rr),e,eunit,unit,rr[0]['source_id'],len(rr)))
def rows(q,args=()):return c.execute(q,args).fetchall()
for r in rows("select distinct source_id,panel_id from int_layer_obs where source_id like 'A+:erasmy_%' or source_id='A2:erasmy_E1'"):
 sid,panel=r; site,ctx,forest=panel.split('|')
 if site=='E1':
  # Same seven dates for all 6 detectors, avoiding overlap with the pooled E1.
  s='A2:belarus_matched_nights'
  rr=rows("select * from int_layer_obs where source_id=? and panel_id=?",(s,ctx))
  dates=[{x['period'] for x in rr if x['layer_rel']==z} for z in (0,.5,1)]
  assert len(dates[0])==7 and dates[0]==dates[1]==dates[2]
  # verify all taxa per night and detector; each source cell counted once
  assert len(rr)==7*3*18
  key=registry('Belarus_E1','Erasmy_2021',site,ctx,'forest_plot','quantitative_rate','A-site','7 common detector nights','matched dates',s,forest+'; exclude both habitats of held plot; acoustic groups retained only as native labels')
  cells(key,rr,'active_minutes',7)
 else:
  rr=rows("select * from int_layer_obs where source_id=? and panel_id=?",(sid,panel))
  assert len(rr)==54 and all(x['effort']>0 for x in rr)
  key=registry('Belarus_E1','Erasmy_2021',site,ctx,'forest_plot','quantitative_rate','A-site-rate','detector nights per layer','pooled periods; exact matched dates not documented',sid,forest+'; not matched-night validation; acoustic groups retained only as native labels')
  cells(key,rr,'active_minutes')
for site,ctx in [('P2','secondary forest'),('P3','primary forest')]:
 sid='A2:polillo_panels_effort';rr=rows("select * from int_layer_obs where source_id=? and panel_id=? and method='capture'",(sid,site+' '+ctx))
 assert len(rr)==38 and all(x['effort']>0 for x in rr)
 key=registry('Polillo_Sibulan','Alviola1999_Sibulan',site,ctx,'forest_site','quantitative_rate','A-site','net-nights per layer','pooled survey; layer-specific net effort',sid,'exclude tunnel nets and P1 agroforest; same campaign as A-landscape')
 cells(key,rr,'captures')
# Habitat/season contrasts are retained as panels, not asserted to be distinct physical sites.
for sid,land,study,unit,contexts in [
 ('A:Madre_Selva_2012','Madre_Selva','Madre_Selva_2012','captures',['flooded2012','nonflooded2012']),
 ('A:capture_Pinkaiti','Pinkaiti','Pinkaiti_capture','captures',['logged','unlogged']),
 ('A2:amana_capture_annex','Amana','Amana_capture','captures',['igapo_dry','tf_dry','varzea_dry'])]:
 for ctx in contexts:
  rr=rows("select * from int_layer_obs where source_id=? and panel_id=?",(sid,ctx))
  assert all(x['effort']>0 for x in rr)
  key=registry(land,study,'habitat_unresolved',ctx,'habitat_period','quantitative_rate','A-habitat','source relative or actual layer effort','pooled habitat or season',sid,'physical site identity not established; missing counts excluded; never counted as a forest')
  cells(key,[x for x in rr if x['count'] is not None],unit)
# Nominal-only plot counts, presence and rank, all separate endpoints; no imputed effort.
for r in rows("select * from int_multiforest_panel_v23"):
 land,site,study,endpoint,nt,nl,eligible,note=r
 if land=='Apennines':
  key=registry(land,study,site,'plot','forest_plot','nominal_count','B-site-nominal' if eligible else 'B-site-sparse','2 planned nights; actual effort unknown','pooled','A2:cistrone_plots',note)
  rr=rows("select * from int_layer_obs where source_id='A2:cistrone_plots' and station=?",(site,));cells(key,rr,'acoustic_passes')
 else:
  key=registry(land,study,site,'plot','forest_plot','detection','B-site-detection','not quantitative','pooled','int_guadeloupe_detection_v23',note)
  c.execute("""insert into int_validation_cell_v24 select ?,case when layer='upper' then 1.0 else 0.0 end,taxon_original,null,detected,null,null,'binary_detection','int_guadeloupe_detection_v23',1 from int_guadeloupe_detection_v23 where site=?""",(key,site))
for site, in rows("select distinct site from int_forest_rank_targets_v22 where landscape='Redwood_CA'"):
 key=registry('Redwood_CA','Andreozzi_2019_2020',site,'forest','forest_site','relative_rank','B-site-rank','rounded within-layer composition only','pooled','int_forest_rank_targets_v22','not absolute abundance or effort-adjusted activity')
 for t,lo,hi in rows("select taxon,lower,upper from int_forest_rank_targets_v22 where landscape='Redwood_CA' and site=?",(site,)):
  for z,v in [(0,lo),(1,hi)]:c.execute('insert into int_validation_cell_v24 values(?,?,?,?,?,?,?,?,?,?)',(key,z,t,None,v,None,None,'within_layer_percentage','int_forest_rank_targets_v22',1))
for site in ['green','red']:
 key=registry('Nouragues','Gomes_2021',site,'tower','tower_station','sparse_passes','B-site-sparse','unequal nights; hourly source sparse','paired recorded entries only','A2:nouragues_hourly','no complete observation grid; station not whole forest')
# Quantitative site-holdout pilot. No test plot or sibling habitat enters training.
# Landscape-restricted and context-matched for Belarus; same source species universe;
# species with no resolved key omitted, no overlapping acoustic group double-counting.
panels=rows("select * from int_validation_panel_v24 where status in ('A-site','A-site-rate')")
def matrix(key):
 rr=rows("select concept_key,layer_rel,value,effort from int_validation_cell_v24 where panel_key=? and concept_key is not null",(key,))
 d={}
 for t,z,v,e in rr:
  assert e>0 and (t,z) not in d
  d[t,z]=v/e
 return d
def normalize(d):
 s=sum(d.values());return {k:v/s for k,v in d.items()} if s>0 else None
for p in panels:
 train=[q for q in panels if q['study_block']==p['study_block'] and q['site_key']!=p['site_key'] and (p['landscape']!='Belarus_E1' or q['context']==p['context'])]
 if not train:continue
 target=matrix(p['panel_key']); keys=set(target)
 ms=[matrix(q['panel_key']) for q in train]
 assert all(set(x)==keys for x in ms)
 valid=[normalize(x) for x in ms];valid=[x for x in valid if x is not None]
 y=normalize(target)
 if not valid or y is None:continue
 pred={k:statistics.mean(x[k] for x in valid) for k in keys}
 taxa=sorted({t for t,z in keys});zs=sorted({z for t,z in keys})
 flat={(t,z):sum(pred[t,zz] for zz in zs)/len(zs) for t,z in keys}
 for model,pp in [('other_site_flat_vertical',flat),('other_site_joint_composition',pred)]:
  bc=.5*sum(abs(y[k]-pp[k]) for k in keys)
  # Whole-community layer marginal error (not per-species prediction conditioned on observed presence).
  mae=statistics.mean(abs(sum(y[t,z] for t in taxa)-sum(pp[t,z] for t in taxa)) for z in zs)
  c.execute('insert into int_validation_site_holdout_v24 values(?,?,?,?,?,?,?,?)',(p['panel_key'],p['site_key'],p['landscape'],model,len(valid),len(taxa),bc,mae))
c.commit()
result={'A_landscape':31,'A_site_count':c.execute("select count(*) from (select distinct landscape,site_key from int_validation_panel_v24 where status in ('A-site','A-site-rate'))").fetchone()[0],
'A_site_strict_count':c.execute("select count(*) from (select distinct landscape,site_key from int_validation_panel_v24 where status='A-site')").fetchone()[0],
'panel_status_counts':dict(c.execute('select status,count(*) from int_validation_panel_v24 group by status')),
'cells':c.execute('select count(*) from int_validation_cell_v24').fetchone()[0],
'holdout_summary':[dict(r) for r in rows("select landscape,model,count(*) as panels,avg(bray_curtis) as mean_BC,avg(vertical_share_mae) as mean_layer_MAE from int_validation_site_holdout_v24 group by landscape,model")],
'integrity':c.execute('pragma integrity_check').fetchone()[0]}
assert result['integrity']=='ok'
print(json.dumps(result,indent=2));(pathlib.Path(__file__).parent/'result_v24.json').write_text(json.dumps(result,indent=2)+'\n')
