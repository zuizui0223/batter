import pandas as pd,numpy as np
from pathlib import Path
BASE=Path('../global_functional_niche_atlas_v1') if Path('../global_functional_niche_atlas_v1').exists() else Path('../global_macro')
m=pd.read_csv(BASE/'outputs/global_species_matrix.csv.gz').set_index('accepted_key')
p=pd.read_csv('outputs/profiles.csv.gz').query("dataset=='batbase' and domain=='arthropod' and resolution=='order'")
A=p.pivot(index='accepted_key',columns='prey_label',values='study_equal_weight_share').fillna(0)
t=['digit3_mm','digit5_mm']; c=['bio1_mean','bio4_mean','bio12_mean','bio15_mean']
b=m.join(A,how='inner');b=b[b.complete_climate_diet&(b.diet_invertebrate_pct>=70)].dropna(subset=t+c+['mass_g']);b=b[(b[t+['mass_g']]>0).all(axis=1)];b=b[b.family.map(b.family.value_counts())>=2]
def z(x):return (x-x.mean())/x.std(ddof=0).replace(0,1)
def fit(X,Y):
 X=np.asarray(X);Y=np.asarray(Y);r=Y-X@np.linalg.lstsq(X,Y,rcond=None)[0];return (r*r).sum(),np.linalg.matrix_rank(X)
out=[]
for exclude in ['none']+list(b.family.unique()):
 a=b if exclude=='none' else b[b.family.ne(exclude)]
 Y=np.sqrt(a[A.columns].to_numpy());Y=Y[:,Y.sum(axis=0)>0]
 X=np.column_stack([np.ones(len(a)),z(np.log(a[['mass_g']])),pd.get_dummies(a.family,drop_first=True,dtype=float),z(a[c])]);T=z(np.log(a[t]))
 base,rb=fit(X,Y);e3,r3=fit(np.column_stack([X,T.iloc[:,0]]),Y);e5,r5=fit(np.column_stack([X,T.iloc[:,1]]),Y);e,r=fit(np.column_stack([X,T]),Y)
 if len(a)-r<5:continue
 out.append(dict(exclude_family=exclude,n=len(a),families=a.family.nunique(),residual_df=len(a)-r,digits_given_climate_R2=1-e/base,digit3_given_digit5_R2=1-e/e5,digit5_given_digit3_R2=1-e/e3,adj_digit3_given_digit5=1-(e/(len(a)-r))/(e5/(len(a)-r5)),adj_digit5_given_digit3=1-(e/(len(a)-r))/(e3/(len(a)-r3))))
pd.DataFrame(out).to_csv('outputs/digit_sensitivity.csv',index=False);print(b.family.value_counts());print(pd.DataFrame(out).to_string(index=False))
