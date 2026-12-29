import numpy as np,pandas as pd
from pathlib import Path
p=Path('outputs')
m=pd.read_csv(p/'extended_resource_matrix.csv.gz')
assert len(m)==1476 and m.accepted_key.is_unique
q=pd.read_csv(p/'interaction_type_audit.csv')
assert q.query("dataset=='batbase'").rows.sum()==7184 and q.query("dataset=='pest'").rows.sum()==2157
assert set(q.query("dataset in ['batbase','pest']").interaction_type)<={'eats','preysOn'}
i=pd.read_csv(p/'insect_profiles.csv')
s=i.query("gate=='primary' and scope=='all'").groupby(['version','dataset']).bat.nunique()
assert s['baseline_logghe','batbase']==s['expanded','batbase']==4
assert s['baseline_logghe','pest']==s['expanded','pest']==16
j=pd.read_csv(p/'insect_study_profiles.csv.gz')
assert j.matched.ge(2).all() and (j.matched<=j.exact).all()
assert (j.query("gate=='primary'").matched/j.query("gate=='primary'").exact>=.5).all()
assert (j.query("gate=='coverage25'").matched/j.query("gate=='coverage25'").exact>=.25).all()
a=pd.read_csv(p/'afrobat_order_profiles.csv')
assert np.allclose(a.groupby(['gate','bat']).incidence_share.sum(),1)
b=pd.read_csv(p/'afrobat_overlap.csv')
assert b.query("gate=='all_positive' and guild=='all'").species.iloc[0]==109
assert b.query("gate=='all_positive' and guild=='insect'").species.iloc[0]==76
c=pd.read_csv(p/'afrobat_same_cohort_domains.csv');mem=pd.read_csv(p/'afrobat_same_cohort_membership.csv')
for (gate,trait),g in c.groupby(['gate','trait']):
 assert g.n.nunique()==1 and g.n.iloc[0]==len(mem[(mem.gate==gate)&(mem.trait==trait)])
r=c.query("trait=='peak' and gate=='all_positive' and domain=='coded_space'")
assert r.query("mode=='PGLS0.9'").beta_peak.iloc[0]<0
assert r.query("mode=='family_FE'").status.iloc[0]=='rank_or_df_failure'
f=pd.read_csv(p/'afrobat_broad_habitat_models.csv')
assert f.query("panel=='food_complete'").mixed_families.eq(0).all()
assert f.query("panel=='broad_habitat'").mixed_families.eq(1).all()
p0=pd.read_csv(p/'plant_profiles.csv')
assert p0.query("dataset=='neobat_original' and channel=='flower' and metric=='tree' and gate=='primary'").bat.nunique()==20
assert p0.query("dataset=='neobat_original' and channel=='fruit' and metric=='tree' and gate=='primary'").bat.nunique()==41
v=pd.read_csv(p/'vertical_resource_recheck.csv')
z=v.query("status=='exploratory' and threshold==5")
assert len(z)==1 and z.species.iloc[0]==14 and z.forests.iloc[0]==18 and z.beta_resource.iloc[0]>0
print('PASS: exact 1476-species joins, typed source gate, resource coverage thresholds, matched phylogenetic cohorts, family support, fruit/flower profiles and original vertical model gates')
