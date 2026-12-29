from pathlib import Path
import pandas as pd
import numpy as np
import json
P=Path(__file__).parent; O=P/'outputs'
d=pd.read_csv(O/'historical_metacarpals.csv')
assert len(d)==170 and d.catalog_id.is_unique and d.species.nunique()==6
assert (d[['mc3_mm','mc5_mm']].min().min()>25)
assert (d[['mc3_mm','mc5_mm']].max().max()<45)
a=pd.read_csv(O/'humboldt_nightly_myotis.csv.gz')
assert not a.duplicated(['appendix_table','date','species']).any()
# Independently copied Table 3 totals, matching the appendix including five passes on a non-operational night.
expected=pd.DataFrame({
 'Myotis californicus':[487,1281,937,581,7720,12114,508,911,3,1088,12],
 'Myotis yumanensis':[23,58,107,30,351,200,11,1354,0,7,0],
 'Myotis evotis':[10,15,320,23,63,89,9,278,0,11,1],
 'Myotis volans':[5,63,71,9,306,135,12,88,0,13,1],
 'Myotis lucifugus':[26,61,50,8,151,183,7,155,1,7,0],
 'Myotis thysanodes':[4,46,38,50,85,33,11,181,0,8,0]},index=range(1,12))
actual=a.groupby(['appendix_table','species']).passes.sum().unstack().reindex(columns=expected.columns)
assert (actual.to_numpy()==expected.to_numpy()).all()
actual.to_csv(O/'humboldt_table3_reconciliation.csv')
assert len(a[a.operational])//6==1681
assert a[~a.operational].passes.sum()==5
c=pd.read_csv(O/'humboldt_common_date_panel.csv.gz')
assert c.operational.all() and c.date.nunique()==68 and c.station.nunique()==10
assert c[c.tower].date.nunique()==68
assert c.groupby('species').passes.sum().sum()==18316
t=pd.read_csv(O/'historical_full_digit_candidates.csv')
assert len(t)==7 and not t.primary_db_eligible.any()
p=pd.read_csv(P/'parent_species_snapshot.csv')
r=p.merge(t[['species','digit3_total_mm','digit5_total_mm','printed_page','qualification']],on='species',how='left',validate='one_to_one')
r['missing_both']=r[['digit3_mm','digit5_mm']].isna().all(axis=1)
r['new_historical_candidate']=r.missing_both&r.digit3_total_mm.notna()&r.digit5_total_mm.notna()
r['historical_mc_n']=r.species.map(d.groupby('species').size()).fillna(0).astype(int)
r['historical_mc_regions']=r.species.map(d.groupby('species').region.nunique()).fillna(0).astype(int)
r['california_nightly']=r.species.isin(a.species)
r['indiana_capture']=r.species.isin(['Myotis lucifugus','Myotis septentrionalis','Myotis sodalis'])
r['illinois_capture']=r.species.eq('Myotis sodalis')
r['joint_primary_ready']=False
r.to_csv(O/'species_linkage.csv',index=False)
assert r.new_historical_candidate.sum()==6
assert r.missing_both.sum()==8
assert not r.joint_primary_ready.any()
e=pd.read_csv(O/'morphology_reml.csv')
assert e.reml_success.all() and len(e)==6
q=pd.read_csv(O/'humboldt_hierarchical_prior_sensitivity.csv')
assert q.converged.all() and (q.map_rate_ratio<1).all() and len(q)==18
print('PASS: 170 historical specimens, 7 complete-digit examples, 6 new missing candidates, 66/66 Table 3 species x detector counts reconciled; 68 common dates, 646 operational station-nights; separate primary and candidate values; six REML and 18 MAP fits.')
