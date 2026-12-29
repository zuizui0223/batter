from pathlib import Path
import pandas as pd,numpy as np
P=Path(__file__).resolve().parent;I=P/'inputs';O=P/'outputs'
s=pd.read_csv(I/'jinan_samples.csv');assert (s.kind=='diet').sum()==166 and (s.kind=='env').sum()==36
j=pd.read_csv(O/'nested_diet_partition.csv');assert np.allclose(j.MI_fine_bits,j.MI_order_bits+j.MI_within_order_bits)
q=j[(j.unit.str.startswith('Jinan'))&j['rank'].eq('family')&j.min_reads.eq(10)];assert len(q)==6 and q.p_within_order.eq(.001).all()
assert np.allclose(q.excess_fraction_within_order,q.excess_within_order_bits/(q.excess_within_order_bits+q.excess_order_bits))
g=pd.read_csv(O/'jinan_group_separation.csv');assert len(g[g['rank'].eq('family')])==18
v=pd.read_csv(O/'forest_profile_associations.csv');r=v[(v.endpoint=='diptera_aquatic')&(v.restriction=='all')&(v.min_prey==3)&(v.method=='acoustic')];assert len(r)==1 and r.bats.iloc[0]==7 and r.forests.iloc[0]==4
p=pd.read_csv(O/'apennines_family_resource_projection.csv')
for k,z in p.groupby('alpha'):
 n=z.groupby(['bat','plot']).arm.nunique();assert n.eq(3).all()
 assert z.projected_upper.between(0,1).all()
assert p.bat.nunique()==5
print('PASS: source sample counts, nested MI identity, sensitivity support, frozen forest profile panel, common-support local family columns')
