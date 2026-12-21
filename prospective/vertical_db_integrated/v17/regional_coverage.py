"""Attach the recovered regional horizontal pool to the v16 trait registry (not vertical prediction validation)."""
import pathlib,sqlite3,sys,json
import pandas as pd
p=pathlib.Path(sys.argv[1]);c=sqlite3.connect(p)
q=lambda sql:pd.read_sql_query(sql,c)
o=q('select mdd_id,countryCode,gbifID from int_bulk_gbif_regional_candidate_v12')
r=q('select * from int_global_functional_registry_v16')
cols=['mdd_id','audit_safe_ratio','candidate_ratio','aspect_ratio_candidate','has_any_guild_or_diet','has_behavior_or_curated_guild']
z=o.merge(r[cols],on='mdd_id',validate='m:1')
z=z.drop_duplicates(['countryCode','mdd_id'])
s=z.groupby('countryCode').agg(species=('mdd_id','size'),full_digit_ratio=('audit_safe_ratio','count'),candidate_ratio=('candidate_ratio','count'),aspect_ratio=('aspect_ratio_candidate','count'),guild_or_diet=('has_any_guild_or_diet','sum'),behavior_or_curated_guild=('has_behavior_or_curated_guild','sum')).reset_index()
s['scope']='regional occurrence candidate pool; incomplete where indicated by country receipt; no new vertical observations'
s.to_sql('int_regional_gbif_functional_coverage_v17',c,index=False,if_exists='fail')
s.to_csv(p.parent/'regional_functional_coverage_v17.csv',index=False)
assert c.execute('pragma integrity_check').fetchone()[0]=='ok';c.commit()
print(s.to_string(index=False))
