import pandas as pd,numpy as np
from pathlib import Path
P=Path('../forest31_stage_v5')
v=pd.read_csv(P/'outputs/forest_observed_two_layer.csv')
t=pd.read_csv(P/'inputs/bat_traits.csv.gz').rename(columns={'accepted_key':'bat'})
r=pd.read_csv(P/'inputs/forest_rows.csv.gz').query("landscape_id=='Tolima' and tier=='A' and primary_representation==1")
r=r.pivot(index='accepted_key',columns='layer',values='count').reset_index().rename(columns={'accepted_key':'bat'})
r=r[r.lower+r.upper>=5]
s=r[['bat']].assign(method='capture',forest='Tolima',upper_share=r.upper/(r.lower+r.upper),count_lower=r.lower,count_upper=r.upper)
x=pd.concat([v,s]).merge(t,on='bat',how='left',validate='m:1')
x['genus']=x.bat.str.split('_').str[0]
x['n']=x.count_upper+x.count_lower
x['rank_only']=x.forest=='Tolima'
assert x.forest.nunique()==31 and not x.duplicated(['method','forest','bat']).any()
x.to_csv('community.csv',index=False)
def norm(v):
 v=v-v.mean(axis=0)
 return v/np.maximum(np.linalg.norm(v,axis=0),1e-10)
def ranks(a):
 a=np.array(a)
 return pd.Series(a).rank().to_numpy()
rng=np.random.default_rng(1101)
out=[];local=[]
for method,w in x.groupby('method'):
 for trait in ['aspect_ratio','digit3_over_digit5','peak_frequency_khz','wing_loading_N_m2']:
  q=w.dropna(subset=[trait]).copy();q=q[q[trait]>0]
  names=q.drop_duplicates('bat').set_index('bat')
  L=np.log(names[trait].values)
  perms=np.array([rng.permutation(len(L)) for _ in range(4999)])
  within=np.tile(np.arange(len(L)),(4999,1))
  for idx in names.groupby('genus').indices.values():
   within[:,idx]=idx[np.argsort(rng.random((4999,len(idx))),axis=1)]
  sets={key:np.column_stack([L,L[a].T]) for key,a in [('free',perms),('genus',within)]}
  for panel in ['all','known','min10','fruit','insect']:
   y=q if panel=='all' else q[~q.rank_only]
   if panel=='min10':y=y[y.n>=10]
   if panel=='fruit':y=y[y.diet_fruit_pct>=50]
   if panel=='insect':y=y[y.diet_invertebrate_pct>=50]
   scores=[];members=[]
   for f,z in y.groupby('forest'):
    if len(z)<3 or z.upper_share.nunique()<2 or z[trait].nunique()<2:continue
    idx=names.index.get_indexer(z.bat)
    v=norm(ranks(z.upper_share))
    # Spearman with ties: within each permutation, rank in the local community
    vals=[]
    for key,a in sets.items():
     A=a[idx];rank=pd.DataFrame(A.T).rank(axis=1).values.T
     vals.append(v@norm(rank))
    scores.append(vals);members.extend(z.bat)
    if panel=='all' or panel=='known':
     i,j=np.triu_indices(len(z),1);h=z.upper_share.values
     D=abs(L[idx[i]]-L[idx[j]]);G=abs(h[i]-h[j])
     local.append([method,trait,panel,f,len(z),vals[0][0],np.mean(G),norm(ranks(D))@norm(ranks(G)) if f!='Tolima' and G.std()>0 else np.nan])
   if not scores:continue
   A=np.array(scores);u=A.mean(axis=0);obs=u[0,0];mu=u[1,1:].mean()
   out.append([method,trait,panel,len(scores),len(set(members)),len(members),sum(A[:,0,0]>1e-9),obs,np.median(A[:,0,0]),np.mean(abs(u[0])>=abs(obs)-1e-9),mu,np.mean(abs(u[1]-mu)>=abs(obs-mu)-1e-9)])
pd.DataFrame(out,columns='method trait panel forests species rows positive mean_rho median_rho p_species genus_null p_genus'.split()).to_csv('macro.csv',index=False)
pd.DataFrame(local,columns='method trait panel forest n rho mean_gap gap_rho'.split()).to_csv('forest_effects.csv',index=False)
