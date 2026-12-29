import pandas as pd,numpy as np,re,itertools
from pathlib import Path
BASE=Path('../global_functional_niche_atlas_v1') if Path('../global_functional_niche_atlas_v1').exists() else Path('../global_macro')
RAW=Path('../../database/tables/food_links.csv.gz') if Path('../../database/tables/food_links.csv.gz').exists() else BASE/'inputs/food_links.csv.gz'
x=pd.read_csv(RAW);r=pd.read_csv('inputs/fricke_net.long0.tsv',sep='\t',low_memory=False)
r=r[r['animal.order'].eq('Chiroptera')].dropna(subset=['animal.accepted.species','plant.accepted.species','study.id'])
Q=r.groupby(['animal.accepted.species','plant.accepted.species','study.id']).value.max().reset_index()
a=x[x.source.str.contains('seed-dispersal',na=False)].drop_duplicates(['name_original','food','study']); y=a.merge(Q,left_on=['name_original','food','study'],right_on=['animal.accepted.species','plant.accepted.species','study.id'],how='left')
bad=y[y.value.eq(0)]
pd.DataFrame([{'legacy_exact_links':len(y),'positive':y.value.gt(0).sum(),'zero_only':len(bad),'unmatched':y.value.isna().sum()}]).to_csv('outputs/legacy_fricke_audit.csv',index=False)
# omit exact discordant seed-dispersal entries for sensitivity, no permanent deletion of main
keys=set(zip(bad.name_original,bad.food,bad.study))
m=pd.read_csv(BASE/'outputs/global_species_matrix.csv.gz')
D=['diet_invertebrate_pct','diet_vert_endo_pct','diet_vert_ecto_pct','diet_fish_pct','diet_vert_unknown_pct','diet_scavenge_pct','diet_fruit_pct','diet_nectar_pct','diet_seed_pct','diet_plantother_pct']
q=m[m.complete_climate_diet].set_index('accepted_key'); t=np.sqrt(q[D]/100)
def compare(f):
 f=f[f.accepted_key.isin(q.index)&f.study.notna()&f.food.notna()].copy()
 f['label']=f.food.astype(str).str.strip().str.lower().str.replace(r'\s+',' ',regex=True)
 f=f[f.label.str.fullmatch(r'[a-z][a-z-]+ [a-z][a-z-]+')&~f.label.str.endswith((' sp',' spp',' indet',' unknown'))]
 f['kind']=np.select([f.food_kind.str.startswith('plant',na=False),f.food_kind.str.contains('insect|arthropod|arachnid',case=False,na=False)],['plant','arthropod'],default='other');f=f[f.kind.ne('other')]
 rows=[]
 for (src,study,kind),g in f.groupby(['source','study','kind']):
  z=g.groupby('accepted_key').label.agg(set);z=z[z.map(len)>=5]
  for a,b in itertools.combinations(z.index,2):
   A,B=z[a],z[b];rows.append([src,study,kind,a,b,1-len(A&B)/len(A|B),np.linalg.norm(t.loc[a]-t.loc[b])/np.sqrt(2)])
 rows=pd.DataFrame(rows,columns=['source','study','kind','a','b','jaccard','broad'])
 s=rows.groupby(['source','study','kind']).apply(lambda g:pd.Series({'species':len(set(g.a)|set(g.b)),'pairs':len(g)})).reset_index()
 s['study_norm']=s.study.str.strip().str.lower().str.replace(r'\s+',' ',regex=True);s=s.sort_values(['species','pairs','source'],ascending=[False,False,True]).drop_duplicates(['study_norm','kind'])
 p=rows.merge(s[['source','study','kind']],on=['source','study','kind'])
 return dict(studies=len(s),pairs=len(p),same_coarse=int(p.broad.eq(0).sum()),same_coarse_jaccard_ge_half=int((p.broad.eq(0)&p.jaccard.ge(.5)).sum()))
remove=x.source.str.contains('seed-dispersal',na=False)&pd.Series([v in keys for v in zip(x.name_original,x.food,x.study)],index=x.index)
pd.DataFrame([dict(panel='original',**compare(x)),dict(panel='drop_exact_discordances',**compare(x[~remove]))]).to_csv('outputs/legacy_fricke_sensitivity.csv',index=False)
print(pd.read_csv('outputs/legacy_fricke_sensitivity.csv').to_string(index=False))
