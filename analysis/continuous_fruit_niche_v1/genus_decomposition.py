"""Post-result descriptive decomposition, no new confirmatory tests."""
from pathlib import Path
import pandas as pd,numpy as np
P=Path(__file__).resolve().parent
A=pd.read_csv(P/'bridge_cases.csv.gz')
out=[];gen=[]
for (r,e,lab),a in A.groupby(['region','endpoint','panel']):
 if r!='New' or e not in ['plant_height_m','fruit_width_mm'] or len(a)<10:continue
 for controls,support in [(['mass'],'all'),(['mass','finger','peak'],'all'),(['mass'],'multi_species_genera')]:
  a0=a.dropna(subset=controls).copy()
  if support=='multi_species_genera':
   counts=a0.groupby('genus').bat.nunique();a0=a0[a0.genus.isin(counts[counts>=2].index)].copy()
  a0=a0[a0.groupby('forest').bat.transform('size')>=2].reset_index(drop=True)
  if a0.bat.nunique()<6:continue
  sp=a0.drop_duplicates('bat').set_index('bat')
  sp['between']=sp.groupby('genus').value.transform('mean')
  sp['within']=sp.value-sp.between
  sd=sp.value.std(ddof=0)
  for g,x in sp.groupby('genus'):
   if lab=='primary' and len(controls)==1 and support=='all':gen.append([e,g,len(x),np.exp(x.value.mean()),x.value.std(ddof=0),len(a0[a0.genus==g]),a0[a0.genus==g].forest.nunique(),a0[a0.genus==g].upper.mean()])
  x=sp[['between','within']+controls].copy()
  x[['between','within']]=x[['between','within']]/sd
  for c in controls:x[c]=(x[c]-x[c].mean())/x[c].std(ddof=0)
  z=x.loc[a0.bat].to_numpy().copy();y=a0.upper.to_numpy().copy()
  w=1/a0.groupby('forest').bat.transform('size').to_numpy()
  for j in a0.groupby('forest').indices.values():z[j]-=z[j].mean(0);y[j]-=y[j].mean()
  z*=np.sqrt(w[:,None]);y*=np.sqrt(w)
  if np.linalg.matrix_rank(z)<z.shape[1]:continue
  b=np.linalg.lstsq(z,y,rcond=None)[0]
  out.append([e,lab,support,'+'.join(controls),a0.forest.nunique(),len(sp),sp.genus.nunique(),b[0],b[1],np.var(sp.between)/np.var(sp.value)])
pd.DataFrame(out,columns=['endpoint','panel','support','controls','forests','bats','genera','beta_between_genus','beta_within_genus','diet_variance_between_genus']).to_csv(P/'genus_decomposition.csv',index=False)
pd.DataFrame(gen,columns=['endpoint','genus','species','geom_mean_diet_trait','log_trait_sd','capture_records','forests','unadjusted_upper_mean']).to_csv(P/'genus_summary.csv',index=False)
