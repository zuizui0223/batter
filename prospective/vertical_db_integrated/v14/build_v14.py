"""Append pinned CT skeletal measurements and source-level vertical audit; preserve v13."""
import argparse,base64,hashlib,json,pathlib,re,sqlite3,shutil,urllib.request
import pandas as pd
import numpy as np
from read_handwing import read
P=pathlib.Path(__file__).resolve().parent
p=argparse.ArgumentParser();p.add_argument('base');p.add_argument('output');p.add_argument('raw');p.add_argument('--fixture',action='store_true');args=p.parse_args()
raw=pathlib.Path(args.raw);raw.mkdir(parents=True,exist_ok=True)
out=pathlib.Path(args.output);out.parent.mkdir(parents=True,exist_ok=True)
assert pathlib.Path(args.base).resolve()!=out.resolve()
sha='86f925db52fa670806422bedc10b4b8d3255d455'
files={'handwing_array_nov_08_2023.RData':'92932bbb6688cbbbef8e32b30dba87717de6e0f772e0b6bccfc1f89c925db147','Bat_CT_process_list_Andrew_only_upload_copy.csv':'d829a6a3bd8019833a0e41a27537020244ddab6407c86b525f74ed146e49f1a2','Figure_2_final.R':'9f10eddae4484896c75626a48b48c1bb5414c8b367ecf563dfda5e8a612033a2','LICENSE':'a2010f343487d3f7618affe54f789f5487602331c0a8d03f49e9a7c547cf0499'}
manifest=[]
snapshot=json.loads((P/'orkney_cc0_snapshot.json').read_text())
for f,d in files.items():
 url=f'https://raw.githubusercontent.com/aorkney/Bats_n_Birds/{sha}/{f}'
 v=raw/f
 if not v.exists():
  v.write_bytes(base64.b64decode(snapshot[f],validate=True))
 assert hashlib.sha256(v.read_bytes()).hexdigest()==d,f
 manifest.append(dict(file=f,sha256=d,url=url,source_doi='10.5281/zenodo.13742208',article_doi='10.1038/s41559-024-02572-9',license='CC0'))
r=(raw/'Figure_2_final.R').read_text()
assert 'total.second.finger[i] <- handwing.array[,,i][12,2]' in r and 'total.fourth.finger[i] <- handwing.array[,,i][18,2]' in r
a,l,x,s=read(raw/'handwing_array_nov_08_2023.RData')
assert l[11]=='Finger_II_phalanx_4' and l[17]=='Finger_IV_phalanx_3' and x[1]=='y'
assert np.isfinite(a[[11,17],1,:]).all() and (a[[11,17],1,:]>0).all()
md=pd.read_csv(raw/'Bat_CT_process_list_Andrew_only_upload_copy.csv')
md=md[md.Shi_match.isin(s)].copy();assert len(md)==111 and md.Shi_match.is_unique and md.Handwing.eq('Yes').all()
md=md.set_index('Shi_match').loc[s].reset_index()
shutil.copy2(args.base,out);c=sqlite3.connect(out);b=sqlite3.connect(args.base)
def q(x):return pd.read_sql_query(x,c)
def put(n,d):d.to_sql(n,c,index=False,if_exists='fail')
def norm(v):return re.sub(r'[^a-z]+','_',str(v).lower()).strip('_')
m=q('select id as mdd_id,mdd_key,continentDistribution from int_mdd_chiroptera_species_v11 where extinct=0')
assert len(m)==1476 and m.mdd_key.is_unique
ids=m.set_index('mdd_key').mdd_id.to_dict()
alerts=set(q('select concept_key from int_taxonomy_alerts_v8').concept_key)
reg=q('select mdd_id,mdd_key,archive_digit3_over_digit5 as v13_ratio from int_global_functional_registry_v13')
assert len(reg)==1476 and reg.v13_ratio.notna().sum()==67
rows=[]
for i,t in md.iterrows():
 k=norm(str(t.Genus)+' '+str(t.Species))
 voucher=norm(t.Name);vk='_'.join(voucher.split('_')[:2])
 d3=float(a[11,1,i]);d5=float(a[17,1,i])
 flag='eligible_adult_exact'
 if str(t.Lifestage).lower()!='adult':flag='hold_nonadult'
 elif k not in ids:flag='hold_not_exact_mdd'
 elif vk!=k:flag='hold_voucher_name_disagreement'
 elif k in alerts:flag='hold_existing_taxonomy_alert'
 rows.append(dict(phylogeny_label=t.Shi_match,specimen_name=t.Name,specimen_taxon=k,voucher_binomial=vk,mdd_id=ids.get(k),life_stage=t.Lifestage,sex=t.Sex,morphosource=t.MorphoSource,notes=t.Notes,phylogeny_label_disagrees=int(norm(t.Shi_match)!=k),digit3_source_coordinate=d3,digit5_source_coordinate=d5,digit3_over_digit5=d3/d5,status=flag,method='CT skeletal cumulative digit coordinates; article Figure_2_final.R indices 12,18',source_doi='10.5281/zenodo.13742208'))
d=pd.DataFrame(rows)
eligible=d.status.eq('eligible_adult_exact')
dup=d.loc[eligible,'mdd_id'].duplicated(keep=False)
d.loc[dup[dup].index,'status']='hold_duplicate_mdd'
accepted=d[d.status.eq('eligible_adult_exact')].copy()
assert accepted.mdd_id.is_unique
put('int_bulk_orkney_handwing_v14',d)
put('int_bulk_orkney_source_v14',pd.DataFrame(manifest))
j=reg.merge(m,on=['mdd_id','mdd_key'],validate='one_to_one').merge(accepted[['mdd_id','digit3_over_digit5','specimen_name']].rename(columns={'digit3_over_digit5':'ct_ratio','specimen_name':'ct_voucher'}),on='mdd_id',how='left',validate='one_to_one')
j['candidate_ratio']=j.v13_ratio.combine_first(j.ct_ratio)
j['candidate_source']=np.where(j.v13_ratio.notna(),'v13_archive',np.where(j.ct_ratio.notna(),'orkney_ct_adult','missing'))
j['africa_range']=j.continentDistribution.fillna('').str.contains(r'\bAfrica\b',case=False).astype(int)
j['asia_range']=j.continentDistribution.fillna('').str.contains(r'\bAsia\b',case=False).astype(int)
j['scope']='candidate only; CT skeletal versus legacy ratio protocol not assumed interchangeable'
put('int_global_digit_registry_v14',j)
audit=pd.read_csv(P/'seabcru_archive_audit.csv');hits=pd.read_csv(P/'seabcru_remark_hits.csv')
assert len(audit)==26 and audit.rows.sum()==19341 and audit.structured_height_field.sum()==0 and audit.measurement_extension.sum()==0
put('int_seabcru_archive_audit_v14',audit);put('int_seabcru_archive_hits_v14',hits)
aux=pd.DataFrame([dict(species='Cassistrellus yokdonensis',voucher=v,site='Yok Don National Park',country='Vietnam',layer='canopy',count=1,life_stage=age,sex=sex,source='https://pmc.ncbi.nlm.nih.gov/articles/PMC5901079/',effort=None,height_m=None,status='one-sided voucher; overlap with occurrence archive unknown; no paired effort') for v,age,sex in [('ROM 107751','juvenile','male'),('ROM 107765','subadult','female')]])
aux=pd.concat([aux,pd.DataFrame([dict(species=sp,voucher=None,site='Cameroon rainforest project; roost flyway site unspecified',country='Cameroon',layer='elevated net',count=n,life_stage=None,sex=None,source='https://journal.afonet.org/vol95/iss1/art13/JFO-2024-438.pdf',effort=None,height_m=None,net_installation_height_approx_m=8,status='target capture; net installation height not individual capture height; no paired effort; Appendix 1 primary count') for sp,n in [('Hypsignathus monstrosus',11),('Rousettus aegyptiacus',6)]])],ignore_index=True)
put('int_vertical_auxiliary_v14',aux)
put('int_vertical_intake_audit_v14',pd.DataFrame([
 dict(source='Ingle 1993 Makiling',decision='already in canonical A:capture_Makiling',reason='same table and 1325 captures; gap versus canopy context confounded'),
 dict(source='SEABCRU 26 original DwCA archives',decision='no promotion',reason='19341 occurrence rows, no structured height or measurement extension; not paired capture counts'),
 dict(source='Cassistrellus yokdonensis type series',decision='auxiliary only',reason='two canopy vouchers, no height above ground or paired effort'),
 dict(source='Russo et al. 2024 Appendix 1',decision='auxiliary only',reason='17 target captures near roost at approx 8 m net installation height; no paired effort; primary supplement reports 6 Rousettus, not blog count'),
 dict(source='Tanshi et al. 2021 Nigeria',decision='already in canonical B:tanshi2021',reason='existing quarantined source; unknown effort')]))
names=set(q('select name from sqlite_master').name)
frame='int_default_frame_v9' if 'int_default_frame_v9' in names else 'int_default_frame_v3'
f=q(f"select distinct landscape_id,concept_key from {frame} where tier='A'")
tax=q('select concept_key,current_key,alert from int_species_current')
tax=tax.drop_duplicates('concept_key');f=f.merge(tax,on='concept_key',how='left')
f['key']=f.current_key.combine_first(f.concept_key);f.loc[f.alert.notna(),'key']=None
f=f.merge(j[['mdd_key','v13_ratio','ct_ratio','candidate_ratio']],left_on='key',right_on='mdd_key',how='left')
coverage=f.groupby('landscape_id').agg(species=('concept_key','nunique'),v13_ratio=('v13_ratio','count'),ct_ratio=('ct_ratio','count'),candidate_ratio=('candidate_ratio','count')).reset_index()
put('int_forest_digit_coverage_v14',coverage)
over=j.dropna(subset=['v13_ratio','ct_ratio'])
new=j[j.v13_ratio.isna() & j.ct_ratio.notna()]
summary=dict(fixture=args.fixture,source_specimens=len(d),adult=int(d.life_stage.str.lower().eq('adult').sum()),accepted=len(accepted),status_counts=d.status.value_counts().to_dict(),phylogeny_label_disagrees=int(d.phylogeny_label_disagrees.sum()),v13_ratio_count=int(j.v13_ratio.notna().sum()),v14_candidate_ratio_count=int(j.candidate_ratio.notna().sum()),new_ratio_species=len(new),new_africa_range=int(new.africa_range.sum()),new_asia_range=int(new.asia_range.sum()),new_africa_or_asia_range=int((new.africa_range|new.asia_range).sum()),overlap=len(over),overlap_spearman=float(over.v13_ratio.corr(over.ct_ratio,method='spearman')) if len(over)>2 else None,overlap_median_absolute_difference=float((over.v13_ratio-over.ct_ratio).abs().median()) if len(over) else None,tier_a_forests=len(coverage),tier_a_species_forest_new_coverage=int((coverage.candidate_ratio-coverage.v13_ratio).sum()),new_tier_a_forests=0,archive_datasets=len(audit),archive_records_screened=int(audit.rows.sum()),auxiliary_canopy_vouchers=int(aux.voucher.notna().sum()),auxiliary_elevated_capture_total=int(aux[aux.voucher.isna()]["count"].sum()),auxiliary_source_rows=len(aux))
if 'int_bulk_gbif_regional_candidate_v12' in names:
 regional=q('select distinct countryCode,mdd_id from int_bulk_gbif_regional_candidate_v12').merge(j[['mdd_id','v13_ratio','ct_ratio','candidate_ratio']],on='mdd_id',validate='many_to_one')
 cr=regional.groupby('countryCode').agg(species=('mdd_id','nunique'),v13_ratio=('v13_ratio','count'),ct_ratio=('ct_ratio','count'),candidate_ratio=('candidate_ratio','count')).reset_index()
 put('int_regional_digit_coverage_v14',cr);cr.to_csv(out.parent/'regional_digit_coverage_v14.csv',index=False)
 u=regional.drop_duplicates('mdd_id')
 summary.update(regional_candidate_species=len(u),regional_v13_ratio=int(u.v13_ratio.notna().sum()),regional_v14_ratio=int(u.candidate_ratio.notna().sum()))
for obj,sql in b.execute("select name,sql from sqlite_master where sql is not null"):
 assert c.execute('select sql from sqlite_master where name=?',(obj,)).fetchone()[0]==sql,obj
if not args.fixture:
 assert frame=='int_default_frame_v9'
 assert c.execute('select count(*),count(distinct landscape_id) from int_default_frame_v9').fetchone()==(3491,50)
 assert len(coverage)==31
b.close()
assert c.execute('pragma integrity_check').fetchone()[0]=='ok'
c.close()
for fn,df in [('orkney_specimens_v14.csv',d),('global_digit_registry_v14.csv',j),('forest_digit_coverage_v14.csv',coverage),('new_digit_ratio_v14.csv',new),('digit_ratio_overlap_v14.csv',over)]:df.to_csv(out.parent/fn,index=False)
(out.parent/'result_v14.json').write_text(json.dumps(summary,indent=2,allow_nan=False,default=int)+'\n')
print(json.dumps(summary,indent=2,default=int))
