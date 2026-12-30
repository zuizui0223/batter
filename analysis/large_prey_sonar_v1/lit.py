import pandas as pd,numpy as np
d=pd.read_csv('batg3_Diet_database.csv',encoding_errors='replace');d['key']=d.Bat_spp.str.lower().str.strip().replace({'pipistrellus_subflavus':'perimyotis_subflavus'})
s=pd.read_csv('../prey_sonar_v1/species.csv',index_col=0)
d=d[d.key.isin(s.index)].copy()
d['prey']=d.Species.str.strip().str.lower()
d.loc[~d.prey.str.fullmatch('[a-z]+ [a-z-]+',na=False),'prey']=np.nan
a=pd.read_csv('tr1_0_traits.csv');b=pd.read_csv('tr0_0_FinalBiomassEstimates.csv',encoding='latin1')
w=pd.concat([a.validName,b.SPECIES]).str.lower()
d['size_ref']=d.prey.isin(w.dropna())
d.groupby('key').agg(rows=('key','size'),papers=('Article_Title','nunique'),species_names=('prey','nunique'),overlap=('size_ref','sum')).join(s.freq).to_csv('literature.csv')
print(d.shape,d.key.nunique(),d.prey.nunique(),d.size_ref.sum())
