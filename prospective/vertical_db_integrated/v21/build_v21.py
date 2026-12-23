import csv,sqlite3,sys,pathlib,shutil,json,collections,statistics
base,out=map(pathlib.Path,sys.argv[1:3]);out.parent.mkdir(parents=True,exist_ok=True);assert base.resolve()!=out.resolve();shutil.copy2(base,out)
root=pathlib.Path(__file__).parent
source='https://www.academia.edu/7270152/On_a_collection_of_bats_Chiroptera_from_Kikwit_Democratic_Republic_of_the_Congo'
with sqlite3.connect(out) as c:
 c.execute('''create table int_kikwit_digit_measurement_v21 (source_table integer,taxon_original text,scope text,record text,n integer,meta3 real,ph31 real,ph32 real,ph33 real,meta5 real,ph51 real,ph52 real,reported_d3 real,reported_d5 real,gate text,mdd_key text, mapping text,d3_mm real,d5_mm real,ratio_source_native real,source_url text,primary key(source_table,taxon_original,record))''')
 refs=collections.defaultdict(list)
 for r in csv.DictReader((root/'kikwit_digits.csv').open()):
  name=r['taxon']; key=name.lower().replace(' ','_')
  direct=c.execute('select mdd_key from int_mdd_chiroptera_species_v11 where mdd_key=? and extinct=0',(key,)).fetchall()
  if direct: mapping='exact_mdd'
  else:
   syn=c.execute('select distinct MDD_species from int_mdd_chiroptera_synonyms_v11 where lower(MDD_original_combination)=lower(?)',(name,)).fetchall()
   assert len(syn)==1,(name,syn);key=syn[0][0].lower().replace(' ','_');mapping='unique_mdd_synonym'
   assert c.execute('select count(*) from int_mdd_chiroptera_species_v11 where mdd_key=? and extinct=0',(key,)).fetchone()[0]==1
  r['n']=int(r['n']); r['table']=int(r['table'])
  for col in ['meta3','ph31','ph32','ph33','meta5','ph51','ph52','reported_d3','reported_d5']:r[col]=float(r[col]) if r[col] else None
  a=sum(r[k] or 0 for k in ['meta3','ph31','ph32','ph33']);b=sum(r[k] for k in ['meta5','ph51','ph52'])
  if r['reported_d3'] is not None:
   assert abs(a-r['reported_d3'])<=0.21 and abs(b-r['reported_d5'])<=0.21
   a,b=r['reported_d3'],r['reported_d5']
  if r['gate'].startswith('hold_phalanx') or r['gate'].startswith('hold_flattened'): a=None
  ratio=a/b if a else None
  c.execute('insert into int_kikwit_digit_measurement_v21 values ('+','.join(['?']*21)+')',tuple(r[k] for k in ['table','taxon','scope','record','n','meta3','ph31','ph32','ph33','meta5','ph51','ph52','reported_d3','reported_d5','gate'])+(key,mapping,a/10 if a else None,b/10,ratio,source))
  if r['gate']=='eligible':refs[key].append((a,b,r['n'],r['scope']))
 c.execute('create table int_kikwit_species_ratio_v21 (mdd_key text primary key,ratio real,n integer,estimator text,source_url text)')
 for key,rr in refs.items():
  if len(rr)>1:
   assert all(x[2]==1 for x in rr)
   ratio=statistics.mean(x[0]/x[1] for x in rr);estim='mean_individual_ratio'
  else:
   ratio=rr[0][0]/rr[0][1];estim='ratio_of_component_means' if rr[0][2]>1 else 'individual_ratio'
  c.execute('insert into int_kikwit_species_ratio_v21 values (?,?,?,?,?)',(key,ratio,sum(x[2] for x in rr),estim,source))
 # Preserve historical registry in full; new source does not overwrite existing candidate or safe values.
 c.execute('''create table int_global_functional_registry_v21 as select r.*,k.ratio as kikwit_ratio,k.n as kikwit_n,k.estimator as kikwit_estimator,
 coalesce(r.candidate_ratio,k.ratio) as candidate_ratio_v21,
 coalesce(r.audit_safe_ratio,case when r.candidate_ratio is null then k.ratio end) as audit_safe_ratio_v21,
 case when r.candidate_ratio is not null then r.candidate_source when k.ratio is not null then 'kikwit_1999_adult' else 'missing' end as candidate_source_v21
 from int_global_functional_registry_v18 r left join int_kikwit_species_ratio_v21 k using(mdd_key)''')
 c.execute('''create table int_forest_digit_coverage_v21 as with pairs as (
 select distinct f.landscape_id,coalesce(s.current_key,f.concept_key) as mdd_key from int_default_frame_v9 f
 left join int_species_current s on f.concept_key=s.concept_key where f.tier='A' and s.alert is null
 ) select p.landscape_id,count(*) species,count(r.audit_safe_ratio) prior_safe,count(r.audit_safe_ratio_v21) v21_safe
 from pairs p left join int_global_functional_registry_v21 r using(mdd_key) group by p.landscape_id''')
 q=lambda sql:c.execute(sql).fetchone()[0]
 res=dict(raw_rows=q('select count(*) from int_kikwit_digit_measurement_v21'),source_taxa=q('select count(distinct taxon_original) from int_kikwit_digit_measurement_v21'),eligible_species=q('select count(*) from int_kikwit_species_ratio_v21'),new_safe=q('select count(*) from int_global_functional_registry_v21 where audit_safe_ratio is null and audit_safe_ratio_v21 is not null'),old_safe=q('select count(audit_safe_ratio) from int_global_functional_registry_v21'),new_total_safe=q('select count(audit_safe_ratio_v21) from int_global_functional_registry_v21'),new_total_candidate=q('select count(candidate_ratio_v21) from int_global_functional_registry_v21'),forest_delta=list(c.execute('select * from int_forest_digit_coverage_v21 where v21_safe>prior_safe')),added_species=list(c.execute('select mdd_key,kikwit_ratio,kikwit_n from int_global_functional_registry_v21 where audit_safe_ratio is null and audit_safe_ratio_v21 is not null')),tier_a=q("select count(distinct landscape_id) from int_default_frame_v9 where tier='A'"))
 assert res['raw_rows']==22 and res['source_taxa']==15 and res['tier_a']==31 and res['old_safe']==156
 (out.parent/'result_v21.json').write_text(json.dumps(res,indent=2)+'\n');print(json.dumps(res,indent=2))
