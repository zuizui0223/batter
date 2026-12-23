import csv,sqlite3,sys,pathlib,shutil,json,collections,statistics,itertools,math
base,out=map(pathlib.Path,sys.argv[1:3]);out.parent.mkdir(parents=True,exist_ok=True);assert base.resolve()!=out.resolve();shutil.copy2(base,out)
root=pathlib.Path(__file__).parent
fr='https://gmhl.asso.fr/wp-content/uploads/2023/06/GMHL_2020_Stratification-verticale-activite-chiropteres-forestiers.pdf'
bor='https://doi.org/10.1017/S0030605306001190'
with sqlite3.connect(out) as c:
 c.execute('create table int_new_forest_observations_v22 (landscape text,source text,taxon text,layer text,value real,unit text,effort_hours real,locator text,primary key(landscape,taxon,layer))')
 for fname,land,src,cols,unit,eff,loc in [
 ('limousin.csv','Limousin',fr,('lower_pct','upper_pct'),'percent_exclusive_weighted_contacts',(None,None),'Table 7; pooled 2014–2020; simultaneous equal listening effort'),
 ('tanjung.csv','Tanjung_Puting',bor,('ground','canopy'),'mist_net_captures',(16,42),'Results p450; methods; excludes harp traps; upper and lower sampling hours differ')]:
  for r in csv.DictReader((root/fname).open()):
   for layer,k,h in zip(('lower','upper'),cols,eff):
    c.execute('insert into int_new_forest_observations_v22 values (?,?,?,?,?,?,?,?)',(land,src,r['taxon'],layer,float(r[k]),unit,h,loc))
 c.execute('create table int_forest_rank_targets_v22 (landscape text,site text,study_block text,method text,taxon text,lower real,upper real,unit text,rank_score real,prior_exposure text,primary key(landscape,site,taxon))')
 def key(s): return s.strip().lower().replace(' ','_')
 def add(land,site,block,method,taxon,lo,hi,unit,exposure):
  if lo is None or hi is None or lo+hi<=0:return
  c.execute('insert into int_forest_rank_targets_v22 values (?,?,?,?,?,?,?,?,?,?)',(land,site,block,method,taxon,lo,hi,unit,hi/(lo+hi),exposure))
 for n,lo,hi in c.execute("select taxon,min(case when layer='lower' then value end),min(case when layer='upper' then value end) from int_new_forest_observations_v22 where landscape='Limousin' group by taxon").fetchall():
  add('Limousin','pooled','Barataud_Giosa_2020','acoustic',key(n),lo,hi,'exclusive_weighted_contact_pct','new_to_v9_frame')
 # Rank in two layers is invariant to a common multiplicative layer effort correction;
 # this does not resolve differences in species-specific detectability/timing.
 for src,land,block,col,method in [
 ('B:iwokrama','Iwokrama','Lim_Engstrom_2001','proportion','capture'),
 ('B:bonaccorso_bci','BCI','Bonaccorso_1979','count','capture'),
 ('B:francis_Kuala_Lompat','Kuala_Lompat','Francis_1994','count','capture'),
 ('B:francis_Sepilok','Sepilok','Francis_1994','count','capture'),
 ('B:yurubi','Yurubi','Vasquez_Parra_2015','count','capture'),
 ('B:menzel','SC_pine','Menzel_2005','rate','acoustic')]:
  for n,lo,hi in c.execute(f"select concept_key,max(case when layer_rel=0 then {col} end),max(case when layer_rel=1 then {col} end) from int_default_frame_v9 where source_id=? and concept_key is not null group by concept_key having count(*)=2",(src,)).fetchall():
   add(land,'pooled',block,method,n,lo,hi,col,'existing_auxiliary')
 for site,n,lo,hi in c.execute("select site,taxon_as_published,max(case when layer='ground' then cast(printed_pct as real) end),max(case when layer='treetop' then cast(printed_pct as real) end) from aux_andreozzi_composition group by site,taxon_as_published").fetchall():
  add('Redwood_CA',site,'Andreozzi_2019_2020','acoustic',key(n),lo,hi,'within_layer_composition_pct','existing_auxiliary')
 # Individual layer-composition ratio is rank-equivalent to count ratio up to a site-level constant.
 # Rounding can cause ambiguous ties: exclude such pair comparisons using +/- half reporting unit.
 # Training exclusively uses A landscapes; no target source included.
 hist=collections.defaultdict(list)
 for method,land,panel,taxon,lo,hi in c.execute("""select method,landscape_id,panel_id,concept_key,
 sum(case when layer_rel=0 then count/effort end),sum(case when layer_rel=1 then count/effort end)
 from int_default_frame_v9 where tier='A' and n_layers=2 and concept_key is not null and effort>0
 group by method,landscape_id,panel_id,concept_key having count(distinct layer_rel)=2"""):
  if lo is not None and hi is not None and lo+hi>0:hist[method,land,taxon].append(hi/(lo+hi))
 hist2=collections.defaultdict(list)
 for (method,land,taxon),vs in hist.items():hist2[method,taxon].append(statistics.mean(vs))
 ratios=dict(c.execute('select mdd_key,audit_safe_ratio_v21 from int_global_functional_registry_v21 where audit_safe_ratio_v21 is not null'))
 current={x:y for x,y in c.execute('select concept_key,current_key from int_species_current where alert is null and current_key is not null')}
 c.execute('create table int_forest_rank_eval_v22 (landscape text,site text,study_block text,model text,matched_taxa integer,comparable_pairs integer,concordant integer,discordant integer,tied_prediction integer,accuracy real)')
 def bounds(lo,hi,unit):
  e={'within_layer_composition_pct':.05,'exclusive_weighted_contact_pct':.05,'proportion':.005,'rate':.005}.get(unit,0)
  a,b=max(0,lo-e),hi+e
  d,f=lo+e,max(0,hi-e)
  return (f/(d+f),b/(a+b))
 for land,site,block,method in c.execute('select distinct landscape,site,study_block,method from int_forest_rank_targets_v22').fetchall():
  rr=c.execute('select taxon,lower,upper,unit from int_forest_rank_targets_v22 where landscape=? and site=?',(land,site)).fetchall()
  for model in ['history_A_only','digit_ratio']:
   preds=[]
   for n,lo,hi,u in rr:
    h=hist2.get((method,n)); p=statistics.mean(h) if model=='history_A_only' and h else (ratios.get(current.get(n,n)) if model=='digit_ratio' else None)
    if p is not None:preds.append((p,bounds(lo,hi,u)))
   good=bad=tie=0
   for (a,(l,h)),(b,(l2,h2)) in itertools.combinations(preds,2):
    truth=1 if l>h2 else -1 if l2>h else 0
    if not truth:continue
    pred=(a>b)-(a<b)
    if not pred:tie+=1
    elif truth==pred:good+=1
    else:bad+=1
   n=good+bad+tie
   c.execute('insert into int_forest_rank_eval_v22 values (?,?,?,?,?,?,?,?,?,?)',(land,site,block,model,len(preds),n,good,bad,tie,(good+.5*tie)/n if n else None))
 c.execute('create table int_forest_endpoint_registry_v22 (landscape text,site text,study_block text,endpoint text,status text,note text)')
 for land,site,block in c.execute('select distinct landscape,site,study_block from int_forest_rank_targets_v22').fetchall():
  c.execute('insert into int_forest_endpoint_registry_v22 values (?,?,?,?,?,?)',(land,site,block,'two_layer_rank','conditional_diagnostic','not count/effort Tier A; five Redwood sites nested; Francis sites share source'))
 c.execute('insert into int_forest_endpoint_registry_v22 values (?,?,?,?,?,?)',('Tanjung_Puting','pooled','Struebig_2006','mist_net_captures','sparse_auxiliary','9 ground, 1 canopy; unequal timing; insufficient upper counts'))
 # Published meta-analysis data: preserve exact source fields as community totals only.
 for file,table in [('meta_bat_sites.csv','int_meta_bat_sites_v22'),('meta_bat_plots.csv','int_meta_bat_plots_v22')]:
  with (root/file).open() as f:
   reader=csv.DictReader(f)
   cols=reader.fieldnames
   c.execute('create table '+table+' ('+','.join('"'+x+'" text' for x in cols)+')')
   c.executemany('insert into '+table+' values ('+','.join('?' for _ in cols)+')',([r[x] for x in cols] for r in reader))
 q=lambda s:c.execute(s).fetchone()[0]
 res={'tier_A':q("select count(distinct landscape_id) from int_default_frame_v9 where tier='A'"),'new_observation_rows':q('select count(*) from int_new_forest_observations_v22'),'rank_landscapes':q('select count(distinct landscape) from int_forest_rank_targets_v22'),'rank_sites':q('select count(*) from (select distinct landscape,site from int_forest_rank_targets_v22)'),'rank_study_blocks':q('select count(distinct study_block) from int_forest_rank_targets_v22'),'rank_taxon_site_rows':q('select count(*) from int_forest_rank_targets_v22'),'meta_sites':q('select count(*) from int_meta_bat_sites_v22'),'meta_studies':q('select count(distinct study_id) from int_meta_bat_sites_v22'),'meta_plot_rows':q('select count(*) from int_meta_bat_plots_v22'),'eval':list(c.execute('select * from int_forest_rank_eval_v22'))}
 (out.parent/'result_v22.json').write_text(json.dumps(res,indent=2)+'\n');print(json.dumps(res))
