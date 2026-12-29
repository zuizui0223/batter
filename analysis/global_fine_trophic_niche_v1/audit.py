import pandas as pd, re
from pathlib import Path
BASE=Path('../global_functional_niche_atlas_v1') if Path('../global_functional_niche_atlas_v1').exists() else Path('../global_macro')
NAMES=Path('../../database/tables/species_names.csv.gz') if Path('../../database/tables/species_names.csv.gz').exists() else BASE/'inputs/species_names.csv.gz'
d=pd.read_csv('inputs/globi_fields.csv',low_memory=False)
m=pd.read_csv(BASE/'outputs/global_species_matrix.csv.gz')
print('raw',d.shape,d.columns.tolist())
mp=dict(zip(m.name.str.lower(),m.accepted_key))
n=pd.read_csv(NAMES).dropna(subset=['name_in_source','accepted_key'])
n=n[n.accepted_key.isin(m.accepted_key)].assign(low=lambda x:x.name_in_source.str.lower().str.strip())
for k,p in n.groupby('low'):
 if p.accepted_key.nunique()==1 and k not in mp: mp[k]=p.accepted_key.iloc[0]
d['accepted_key']=d.source_taxon_name.str.lower().str.strip().map(mp)
d['path_chiroptera']=d.source_taxon_path.str.contains(r'(?:^| \| )Chiroptera(?:$| \| )',na=False,regex=True)
d=d[d.accepted_key.notna() & d.path_chiroptera].copy()
d['source']=d.study_source_citation.fillna('unknown')
d['source_short']=d.source.str.split('Accessed at').str[0].str.slice(0,175)
print('matched',len(d),d.accepted_key.nunique()); print(d.groupby('source_short').agg(n=('accepted_key','size'),bats=('accepted_key','nunique'),studies=('study_title','nunique')).sort_values('n',ascending=False).head(65).to_string())
d[['accepted_key','source_taxon_name','target_taxon_name','target_taxon_path','target_taxon_external_id','study_title','study_citation','source','source_short','latitude','longitude','source_specimen_occurrence_id']].to_pickle('inputs/matched.pkl')
