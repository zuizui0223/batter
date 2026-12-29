from pathlib import Path
import sqlite3,json
import pandas as pd,numpy as np
p=Path(__file__).parent;o=p/'outputs';i=p/'inputs'
s=json.loads((o/'summary.json').read_text());f=pd.read_csv(o/'coverage31.csv')
assert len(f)==f.forest.nunique()==s['forests']==31
assert s['rows']==360 and s['species']==141 and s['vertical_forests']==30
assert f.named_local_diet.sum()==6 and f.same_survey_local_diet.sum()==4
assert f.same_campaign_or_survey_diet.sum()==5
assert f.measured_layer_insect_counts.sum()==3 and f.same_period_insect_layer_counts.sum()==1 and not f.matched_layer_fruit_quantity.any()
b=pd.read_csv(i/'bavarian_insect_cells.csv')
assert len(b)==421 and b.consistent.sum()==418 and b[b.consistent].count_sum.sum()==10865
assert b.total_reported.sum()==10933 and b.count_sum.sum()==10931
a=pd.read_csv(i/'bdffp_hymenoptera.csv')
assert len(a)==92 and a.family.nunique()==23 and a.count_inferred.sum()==12835
assert np.array_equal(np.rint(a.reported_percent*a.stratum_total/100).astype(int),a.count_inferred)
assert (a.groupby(['area','layer']).count_inferred.sum()==a.groupby(['area','layer']).stratum_total.first()).all()
d=pd.read_csv(i/'bdffp_diet_edges.csv')
assert len(d)==83 and d.name_original.nunique()==35 and d.groupby('name_original').source_n.first().sum()==252
m=pd.read_csv(i/'morro_diet_counts.csv')
assert len(m)==13 and m.groupby('bat_key').samples.first().sum()==24 and m['count'].sum()==25
r=pd.read_csv(o/'within_species_results.csv');a=r.set_index('model')
assert a.loc['diet_same_survey_genus_min1_fe0','n']==20 and a.loc['diet_same_survey_genus_min2_fe0','n']==14
assert np.isclose(a.loc['diet_same_survey_genus_min1_fe0','beta'],.1587423091674347)
assert np.isclose(a.loc['diet_same_survey_genus_min2_fe0','beta'],.020851129636157623)
pair=pd.read_csv(o/'direct_resource_pair_support.csv')
assert len(pair)==1 and not pair.strict_same_period_comparable_scope.any()
with sqlite3.connect(o/'Forest31_resource_shift.sqlite') as c:
 assert c.execute('pragma integrity_check').fetchone()[0]=='ok'
print('forest31 resource shift validation passed')
