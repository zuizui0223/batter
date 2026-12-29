"""Measured insect survey sensitivity, separate protocols; no total prey imputation."""
from pathlib import Path
import pandas as pd,numpy as np,hashlib
P=Path(__file__).parent;I=P/'inputs';O=P/'outputs'
def save(d,n):d.to_csv(O/n,index=False,compression={'method':'gzip','mtime':0} if n.endswith('.gz') else None)
V=pd.read_csv(P.parent/'forest31_macro_bridge_v1/outputs/forest_species_bridge.csv.gz')
C=pd.read_csv(O/'climate_scores31.csv.gz')
D=pd.read_csv(I/'insect_trait_portfolios.csv.gz')
Q=pd.read_csv(I/'insect_layer_shares.csv')
# Broad Neuroptera_s_l includes more than Neuroptera; no exact match by default.
Q=Q[Q.order.isin(D.order.unique())]
V=V[V.guild.eq('insect')&V.forest.isin(Q.forest.unique())]
rows=[]
for forest,q in Q.groupby('forest'):
 assert q.protocol.nunique()==1 and q.order.is_unique
 for bat in V[V.forest.eq(forest)].bat_key.unique():
  d=D[D.bat.eq(bat)]
  if not len(d):continue
  for arm in list(d.arm.unique())+['uniform_resource']:
   if arm=='uniform_resource':z=q.assign(weight=1.)
   else:z=q.merge(d[d.arm.eq(arm)][['order','weight']],on='order',validate='one_to_one')
   if len(z)!=len(q):continue
   lo=float(z.lower@z.weight);up=float(z.upper@z.weight)
   if lo+up<=0:continue
   h=C.loc[(C.forest==forest)&(C.bat_key==bat),'climate_score'].iloc[0]
   for l,m in [('lower',lo/(lo+up)),('upper',up/(lo+up))]:
    rows.append(dict(forest=forest,bat_key=bat,model=arm,layer=l,conditional_mass=m,climate_score=h,climate_layer_score=h*m,orders=len(z),sampled_order_weight=float(z.weight.sum()) if arm!='uniform_resource' else np.nan,matched_bat_period=bool(z.matched_bat_period.iloc[0]),protocol=z.protocol.iloc[0],scope='; '.join(z.scope.unique())))
S=pd.DataFrame(rows);save(S,'insect_two_layer_columns.csv.gz')
M=S[S.layer.eq('upper')].merge(V[['forest','bat_key','method','upper_share']],on=['forest','bat_key'],validate='many_to_many')
save(M,'insect_matched_observations.csv')
out=[]
for (f,method,model),z in M.groupby(['forest','method','model']):
 p=z.conditional_mass.to_numpy();y=z.upper_share.to_numpy()
 out.append(dict(forest=f,method=method,model=model,n=len(z),orders=z.orders.iloc[0],same_period=z.matched_bat_period.iloc[0],climate_available=int(z.climate_score.notna().sum()),pred_range=float(np.ptp(p)),mse=float(np.mean((p-y)**2)),spearman=pd.Series(p).corr(pd.Series(y),method='spearman') if np.ptp(p)>1e-10 and np.ptp(y)>1e-10 else np.nan))
save(pd.DataFrame(out),'insect_diagnostic_scores.csv')
print(pd.DataFrame(out).query("model in ['uniform_resource','joint']").to_string(index=False))
