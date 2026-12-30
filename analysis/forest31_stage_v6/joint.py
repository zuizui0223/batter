from pathlib import Path
import numpy as np,pandas as pd
P=Path('../forest31_stage_v5');a=pd.read_csv(P/'inputs/named_diet_links.csv.gz');a=a[a.unit.str.contains(r'Andriollo|Bourlat|\|(?:Spain|Portugal|France|Germany|Finland|UK|Southern Europe|Italy|Sweden|Latvia|Belgium|Czech Republic|Portugal and Germany)$')];T=pd.read_csv('traits.csv');F=pd.read_csv('flight.csv');F['order']='Lepidoptera'
B=pd.read_csv(P/'inputs/bat_traits.csv.gz').rename(columns={'accepted_key':'bat'})
rng=np.random.default_rng(196);res=[];mem=[]
for panel,d in [('all',a.merge(T)),('Lep',a[a.order.eq('Lepidoptera')].merge(T)),('flight',a.merge(T).merge(F)),('no_pronuba',a[a.prey.ne('noctua pronuba')].merge(T)),('BatPest',a[a.unit.str.startswith('BatPest')].merge(T))]:
 for m in [3,5]:
  for y in (['size_rank','speed_ms'] if panel=='flight' else ['size_rank']):
   x=d.drop_duplicates(['bat','prey']).groupby('bat')[y].agg(['size','mean']).reset_index()
   for wing in ['aspect_ratio','digit3_over_digit5','wing_loading_N_m2']:
    cols=['mass_g','peak_frequency_khz',wing];z=x[x['size']>=m].merge(B).dropna(subset=cols)
    if len(z)<8:continue
    X=np.log(z[cols].values);Y=z['mean'].values;gen=z.bat.str.split('_').str[0].values
    mem.extend([[panel,m,y,wing,v] for v in z.bat])
    for j in [1,2]:
     C=np.c_[np.ones(len(X)),np.delete(X,j,axis=1)]
     def fit(idx):
      w=C[idx];M=np.eye(len(w))-w@np.linalg.pinv(w);r=M@X[idx,j];s=M@Y[idx]
      return r@s/(np.linalg.norm(r)*np.linalg.norm(s))
     obs=fit(np.ones(len(z),bool));de=[fit(gen!=g) for g in np.unique(gen) if (gen!=g).sum()>=6]
     M=np.eye(len(z))-C@np.linalg.pinv(C);r=M@X[:,j];s=M@Y;ps=[]
     for restricted in [False,True]:
      perm=np.tile(s[:,None],(1,4999))
      for idx in ([np.where(gen==g)[0] for g in np.unique(gen)] if restricted else [np.arange(len(z))]):
       perm[idx]=perm[idx][np.argsort(rng.random((len(idx),4999)),axis=0),np.arange(4999)]
      v=M@perm;null=(r@v)/(np.linalg.norm(r)*np.linalg.norm(v,axis=0));ps.append((1+sum(abs(null)>=abs(obs)-1e-10))/5000)
     res.append([panel,m,y,wing,cols[j],len(z),len(set(gen)),obs,*ps,min(de),max(de)])
pd.DataFrame(res,columns=['panel','minimum','endpoint','wing','term','bats','genera','r','p_residual','p_genus_restricted','delete_min','delete_max']).to_csv('joint.csv',index=False)
pd.DataFrame(mem,columns=['panel','minimum','endpoint','wing','bat']).to_csv('membership.csv',index=False)
