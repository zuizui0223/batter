from pathlib import Path
import pandas as pd,numpy as np
O=Path('outputs')
def read(n):return pd.read_csv(O/(n+'.csv'))
d=read('diet_sample_incidence')
assert d.groupby(['study','rank','unit']).share.sum().sub(1).abs().max()<1e-6
assert d.groupby(['study','rank']).unit.nunique().to_dict()=={('Geneva_Plecotus','Family'):96,('Geneva_Plecotus','Order'):96,('Montana','Family'):156,('Montana','Order'):156}
assert read('montana_sample_gate').primary.sum()==156
p=read('diet_local_congeneric_pairs');q=p.query("rank=='Order' and grain=='region' and temporal=='matched' and min_n==3")
assert q.groupby('study').size().to_dict()=={'Geneva_Plecotus':9,'Montana':8}
assert not p.query("study=='Geneva_Plecotus' and grain=='site'").shape[0]
w=read('wing_local_plecotus').set_index('species');a,b=w.loc['plecotus_auritus'],w.loc['plecotus_austriacus'];assert a.digit5_mm>b.digit5_mm and a.global_digit5_mm<b.global_digit5_mm
assert len(read('wing_local_nyctalus'))==96
assert 'digit3_mm' not in read('wing_local_carollia')
g=read('plecotus_replicated_diet_wing')
for _,x in g.groupby('season'):
    a,b=x.sort_values('species').itertuples(index=False)
    assert a.levins_reported>b.levins_reported and a.geneva_effective_orders_incidence>b.geneva_effective_orders_incidence
r=read('vertical_nouragues_hour_alignment')
assert r._merge.value_counts().to_dict()=={'both':744,'left_only':192}
assert not read('regional_evidence_matrix').local_all_four.any()
assert read('acoustic_local_molossus_species').pulses.sum()==89
print('PASS source-matched counts, exact keys, non-overlap and no imputation gates')
