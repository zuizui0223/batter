# Post-audit extension beyond Neotropics: known fruit interactions and PalmTraits only.
import pandas as pd,numpy as np,re
from pathlib import Path
BASE=Path('../global_functional_niche_atlas_v1') if Path('../global_functional_niche_atlas_v1').exists() else Path('../global_macro')
RAW=Path('../../database/tables/food_links.csv.gz') if Path('../../database/tables/food_links.csv.gz').exists() else BASE/'inputs/food_links.csv.gz'
m=pd.read_csv(BASE/'outputs/global_species_matrix.csv.gz').set_index('accepted_key')
x=pd.read_csv(RAW);a=x[x.source.str.contains('Aziz et al',na=False)&x.food_kind.eq('plant, fruit')&x.accepted_key.isin(m.index)&x.study.notna()].copy()
a=a[a.food.str.fullmatch(r'[A-Z][a-z-]+ [a-z-]+',na=False)].drop_duplicates(['accepted_key','study','food'])
p=pd.read_csv('inputs/PalmTraits_1.0.txt',sep='\t',encoding='latin1')
p=p[p.SpecName.str.fullmatch(r'[A-Z][a-z-]+ [a-z-]+',na=False)&~p.SpecName.duplicated(False)]
p=p[['SpecName','AverageFruitWidth_cm','AverageFruitLength_cm','MaxStemHeight_m','UnderstoreyCanopy']]
t=a.merge(p,left_on='food',right_on='SpecName',how='inner')
out=[]
for x,metric in [('AverageFruitWidth_cm','log_fruit_width_mm'),('AverageFruitLength_cm','log_fruit_length_mm'),('MaxStemHeight_m','log_max_stem_height_m')]:
 t[x]=pd.to_numeric(t[x],errors='coerce')
 z=t[t[x].gt(0)]
 out.append(dict(metric=metric,all_exact_fruit_links=len(a),all_bats=a.accepted_key.nunique(),palm_matched_links=len(z),palm_species=z.food.nunique(),bat_species=z.accepted_key.nunique(),studies=z.study.nunique(),joint_climate_diet=m.loc[z.accepted_key.unique()].complete_climate_diet.sum(),digits=(m.loc[z.accepted_key.unique()].digit3_mm.notna()&m.loc[z.accepted_key.unique()].digit5_mm.notna()).sum()))
# palm-conditioned profile on >=2 distinct identified palms/study; not whole fruit diet
s=[]
for (bat,study),g in t.groupby(['accepted_key','study']):
 for x,metric in [('AverageFruitWidth_cm','log_fruit_width_mm'),('AverageFruitLength_cm','log_fruit_length_mm'),('MaxStemHeight_m','log_max_stem_height_m')]:
  v=g[g[x].gt(0)];v=v.drop_duplicates('food')
  if len(v)<2 or len(v)/len(g)<.5:continue
  s.append(dict(bat=bat,study=study,metric=metric,n=len(v),mean=np.log(v[x]*(10 if 'Fruit' in x else 1)).mean()))
S=pd.DataFrame(s)
pd.DataFrame(out).to_csv('outputs/palm_extension_coverage.csv',index=False)
if not S.empty:
 S.groupby(['bat','metric']).agg(studies=('study','nunique'),mean=('mean','mean'),n_matched=('n','sum')).reset_index().to_csv('outputs/palm_conditioned_profiles.csv',index=False)
print(pd.DataFrame(out).to_string(index=False));print(S.groupby('metric').agg(studies=('study','nunique'),bats=('bat','nunique')).to_string() if not S.empty else 'no eligible')
