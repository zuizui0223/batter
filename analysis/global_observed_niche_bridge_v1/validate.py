import numpy as np,pandas as pd
from pathlib import Path
p=Path('outputs')
v=pd.read_csv(p/'vertical_profiles.csv.gz')
assert len(v)==635 and v.groupby('method').size().to_dict()=={'acoustic':99,'capture':536}
assert not v.duplicated(['unit','bat']).any()
assert (v[['effort_lower','effort_upper']]>0).all().all()
assert np.allclose(v.upper_share,(v.upper/v.effort_upper)/(v.upper/v.effort_upper+v.lower/v.effort_lower))
assert v.upper_share.between(0,1).all()
o=pd.read_csv(p/'observed_three_axis_matrix.csv.gz');assert len(o)==1476 and o.bat.is_unique
assert o.capture_forests.notna().sum()==105 and o.acoustic_forests.notna().sum()==46
assert (o.capture_forests.notna()&o.acoustic_forests.notna()).sum()==10
c=pd.read_csv(p/'coverage.csv')
c=c[(c.threshold==5)&(c.panel=='all')];assert c.set_index('method').species.to_dict()=={'acoustic':46,'capture':105}
for f in ['within_panel_models.csv','tiered_models.csv','matched_food_adjustment.csv']:
 a=pd.read_csv(p/f);ok=a[a.status=='exploratory'];assert (ok.species>=12).all() and (ok.forests>=3).all()
 assert (ok.species-ok['rank']>=5).all()
 for col in a.columns:
  if col.startswith('partial_R2_'):assert ok[col].dropna().between(-1e-8,1+1e-8).all()
m=pd.read_csv(p/'matched_food_adjustment.csv')
k=['threshold','method','food','guild','traits','climate'];assert not m.duplicated(k+['food_included']).any()
for _,g in m.groupby(k):
 assert len(g)==2 and g[['rows','species','forests','panels']].nunique().eq(1).all()
q=m.query("threshold==5 and method=='acoustic' and food=='arthropod_order' and traits=='DIII+DV+peak' and climate")
assert len(q)==2 and q.species.eq(17).all() and (q.beta_DIII<0).all() and (q.beta_DV>0).all()
l=pd.read_csv(p/'native_three_layer_profiles.csv');assert np.allclose(l[['p0','p1','p2']].sum(axis=1),1)
assert np.allclose(l.center,.5*l.p1+l.p2)
assert l.breadth.between(1/3-1e-10,1+1e-10).all()
pa=pd.read_csv(p/'native_three_layer_pairs.csv');assert (pa.similar_center&pa.distinct_breadth).sum()==5
print('PASS: exact 1476-species matrix, strict vertical profiles, coverage, matched row counts, model rank/df gates, native 3-layer diagnostics')
