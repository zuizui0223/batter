import numpy as np,pandas as pd
from scipy.linalg import null_space
from scipy.stats import t
from pathlib import Path
import sys
P=Path('transfer')
g=pd.read_csv(P/'scores.csv').query("model=='integrated' and obs==obs").copy()
T=pd.read_csv(Path(sys.argv[1])/'database/tables/traits.csv.gz').set_index('accepted_key')
cols=['digit3_over_digit5','peak_frequency_khz','call_duration_ms','mass_g']
x=np.log(T.loc[g.key.unique(),cols]);x.columns=['wing','low','long','mass'];x.low*=-1
E=pd.read_csv('canopy.csv').query('radius==5').set_index('cluster').loc[g.forest.unique()]
z=(x-x.mean())/x.std()
print(np.exp(x.describe().loc[['25%','75%']]),E.describe().loc[['25%','75%']])
print('repeated',sum(g.groupby('key').forest.nunique()>=2))
stats=[]
def fit(g,variables,label):
 u=pd.get_dummies(g[['key','forest','method']].astype(str),dtype=float)
 M=null_space(np.column_stack([pd.get_dummies(g.forest+'_'+g.method,dtype=float),pd.get_dummies(g.key,dtype=float)]).T,rcond=1e-9).T
 X={};d=z.loc[g.key].to_numpy();env=E.loc[g.forest]
 for j,k in enumerate(z.columns):
  X['mic_'+k]=d[:,j]*(g.method=='mic').values
  for v in variables:X[v+'_'+k]=d[:,j]*((env[v]-E[v].mean())/E[v].std()).values
 if label in ['guild','genus']:
  group=g.key.map(T.foraging_group).fillna('missing') if label=='guild' else g.key.str.split('_').str[0]
  G=pd.get_dummies(group,dtype=float)
  M=null_space(np.column_stack([pd.get_dummies(g.forest+'_'+g.method,dtype=float),pd.get_dummies(g.key,dtype=float),G.values*env.mosaic.to_numpy()[:,None]]).T,rcond=1e-9).T
 if label=='guild_panel':
  group=g.key.map(T.foraging_group).fillna('missing')
  M=null_space(np.column_stack([pd.get_dummies(g.forest+'_'+g.method+'_'+group,dtype=float),pd.get_dummies(g.key,dtype=float)]).T,rcond=1e-9).T
 Y=M@g.obs.to_numpy()
 A=M@np.array(list(X.values())).T
 V=np.linalg.inv(A.T@A+np.eye(A.shape[1])*9)
 mu=V@A.T@Y;df=len(Y)+4
 sd=np.sqrt(np.diag(V)*(.18+Y@Y-mu@A.T@Y)/df)
 for k,b,se in zip(X,mu,sd):
  if k.startswith('mic'):continue
  v,j=k.rsplit('_',1)
  delta=(E[v].quantile(.75)-E[v].quantile(.25))/E[v].std()*(x[j].quantile(.75)-x[j].quantile(.25))/x[j].std()
  stats.append([label,v,j,len(Y),b,b+t.ppf(.025,df)*se,b+t.ppf(.975,df)*se,t.cdf(b/se,df),delta*b,delta*(b+t.ppf(.025,df)*se),delta*(b+t.ppf(.975,df)*se)])
for v in ['mosaic','spread','centroid_sd','layers','height','gap','middle']:fit(g,[v],'one')
fit(g,['mosaic','layers','gap','middle'],'joint')
fit(g[g.method=='net'],['mosaic'],'net')
for tag in ['guild','genus','guild_panel']:fit(g,['mosaic'],tag)
for f in E.index:fit(g[g.forest!=f],['mosaic'],'omit_'+f)
a=pd.DataFrame(stats,columns='model environment trait contrasts median lo hi p_positive iqr_effect iqr_lo iqr_hi'.split())
a.to_csv(P/'sound.csv',index=False)
print(a.query("model in ['one','joint','net'] and (trait in ['low','long'] or environment=='mosaic')").round(3).to_string(index=False))
w=pd.read_csv(P/'scores.csv').dropna(subset=['obs']).join(E.mosaic,on='forest')
w['error']=abs(w.q-w.obs)
print(w.groupby(['model','forest']).error.mean().groupby(level=0).mean())
print(a.query('model.str.startswith("omit_") and trait=="low"',engine='python')['median'].agg(['min','max']))
