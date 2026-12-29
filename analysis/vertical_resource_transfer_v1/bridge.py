"""Measured local resource bridge, separate external macro descriptive transfer and scenarios."""
from pathlib import Path
import numpy as np,pandas as pd
from scipy.special import expit
from scipy.optimize import minimize
P=Path(__file__).parent;R=P.parents[1]
B=['mass_g','t3','t5','peak_frequency_khz','call_bandwidth_khz'];orders=['Coleoptera','Diptera','Hymenoptera','Lepidoptera','Trichoptera']
b=pd.read_csv(P.parent/'trait_interaction_resource_v1/bat_features.csv.gz').dropna(subset=B+['genus']).set_index('accepted_key')
W=pd.read_csv(P/'order_portfolios.csv.gz').pivot(index='bat',columns=['arm','order'],values='weight')
arms=['generic','mass','DIII','DV','digits','acoustic','joint']
def portfolio(bat,arm,oo):
 w=W.loc[bat,arm].reindex(oo).to_numpy(float)
 assert np.isfinite(w).all() and w.sum()>0
 return w/w.sum(),w.sum()
def frac(upper,lower,w,kind):
 if kind=='relative':
  nz=upper+lower>0
  if not nz.any():return .5
  return (w[nz]@((upper[nz]+.5)/(upper[nz]+lower[nz]+1)))/w[nz].sum()
 return (w@upper+.5)/(w@(upper+lower)+1)
def logit(x):
 x=np.clip(x,1e-6,1-1e-6);return np.log(x/(1-x))
def logistic(train,test,fs):
 X=train[fs].to_numpy(float);T=test[fs].to_numpy(float);mu=X.mean(0);sd=X.std(0);sd[sd<1e-10]=1
 X=np.column_stack([np.ones(len(X)),(X-mu)/sd]);T=np.column_stack([np.ones(len(T)),(T-mu)/sd]);y=train.y.to_numpy()
 # equal bat within training; fixed ridge .5 and unpenalized intercept
 w=(1/train.groupby('bat').bat.transform('size')/train.bat.nunique()).to_numpy()
 pen=np.r_[0,np.ones(len(fs))]
 def f(v):
  s=X@v;return np.dot(w,np.logaddexp(0,s)-y*s)+.25*np.dot(v*pen,v),X.T@(w*(expit(s)-y))+.5*pen*v
 r=minimize(f,np.zeros(X.shape[1]),jac=True,method='L-BFGS-B',options={'maxiter':400,'ftol':1e-12,'gtol':1e-7});assert r.success
 return expit(T@r.x)
def loss(q,p):p=np.clip(p,1e-9,1-1e-9);return -(q*np.log(p)+(1-q)*np.log1p(-p))
# Existing local paired 20 plots, exact species; one alias documented in prior analysis.
s=pd.read_csv(R/'analysis/measured_resource_heights_v1/paired_bat_passes.csv')
s['bat']=s.key.replace({'eptesicus_serotinus':'cnephaeus_serotinus'})
s=s[s.exact&s.n.gt(0)&s.positive_plots.ge(3)&s.bat.isin(b.index)].copy()
s=s.merge(b[B+['genus']],left_on='bat',right_index=True);s['y']=s.canopy/s.n
op=pd.read_csv(R/'analysis/measured_resource_heights_v1/plot_order_counts.csv').set_index(['Plot','Stratum']);local=[]
for row in s.to_dict('records'):
 u=op.loc[(row['Plot'],'canopy')];l=op.loc[(row['Plot'],'ground')]
 upper=u[orders].to_numpy(float);lower=l[orders].to_numpy(float)
 v=dict(row);v['openness']=u['Clear_canopy_%']-l['Clear_canopy_%'];v['total']=logit((upper.sum()+.5)/(upper.sum()+lower.sum()+1))
 for arm in arms:
  w,ret=portfolio(row['bat'],arm,orders);v[arm+'_retention']=ret
  for kind in ['relative','raw']:v[arm+'_'+kind]=logit(frac(upper,lower,w,kind))
 local.append(v)
L=pd.DataFrame(local);L.to_csv(P/'local_features.csv',index=False)
base=B+['openness','total'];pred=[]
for (plot,g),te in L.groupby(['Plot','genus']):
 tr=L[L.Plot.ne(plot)&L.genus.ne(g)]
 if tr.bat.nunique()<2:continue
 models={'direct_structure_total':base}
 for kind in ['relative','raw']:
  for arm in arms:models[arm+'_'+kind]=base+[arm+'_'+kind]
 for model,fs in models.items():
  pp=logistic(tr,te,fs)
  for r,p in zip(te.itertuples(),pp):pred.append([r.Plot,r.bat,r.genus,r.n,r.y,model,p,loss(r.y,p),tr.bat.nunique()])
S=pd.DataFrame(pred,columns=['plot','bat','genus','passes','y','model','p','loss','train_bats'])
S.to_csv(P/'local_held_predictions.csv',index=False)
M=S.groupby(['model','bat']).loss.mean().reset_index().groupby('model').agg(bats=('bat','nunique'),loss=('loss','mean')).reset_index();M.to_csv(P/'local_scores.csv',index=False)
print('LOCAL',L.bat.nunique(),L.Plot.nunique(),len(L),L.n.sum());print(M.to_string(index=False))
# Macro-only portable predicted order composition (not co-located resource field).
z=pd.read_csv(R/'database/tables/layer_records.csv.gz');z=z.query("tier=='A' and method=='acoustic' and primary_representation==1 and n_layers==2").copy();z=z[z.accepted_key.isin(b.index)&z.effort.gt(0)&z['count'].notna()]
z['value']=z['count']/z.effort
q=z.pivot_table(index=['landscape_id','accepted_key'],columns='layer',values=['value','count'],aggfunc='sum').dropna().reset_index()
q.columns=['forest','bat']+[a+'_'+c for a,c in q.columns[2:]]
q=q[q.count_lower+q.count_upper>=5].copy();q['y']=q.value_upper/(q.value_upper+q.value_lower)
q=q.merge(b[B+['genus']],left_on='bat',right_index=True)
# All order vectors are held-genus; use observed-prey predictions not in a local forest.
used=[o for o in W.columns.get_level_values('order').unique() if o!='OTHER']
for arm in arms:
 for o in used:q[arm+'_'+o]=[W.loc[k,(arm,o)] for k in q.bat]
q.to_csv(P/'macro_features.csv.gz',index=False,compression={'method':'gzip','mtime':0})
pred=[]
for split in ['forest','joint']:
 grps=q.groupby(['forest','genus']) if split=='joint' else q.groupby('forest')
 for held,te in grps:
  if split=='joint':forest,g=held;tr=q[q.forest.ne(forest)&q.genus.ne(g)]
  else:forest=held;tr=q[q.forest.ne(forest)]
  if tr.bat.nunique()<10 or tr.forest.nunique()<3:continue
  models={'intercept':[],'direct':B}
  for arm in arms:models[arm]=B+[arm+'_'+o for o in used]
  for model,fs in models.items():
   pp=logistic(tr,te,fs)
   for row,p in zip(te.itertuples(),pp):pred.append([split,row.forest,row.bat,row.genus,row.y,model,p,loss(row.y,p),tr.bat.nunique(),tr.forest.nunique()])
S=pd.DataFrame(pred,columns=['split','forest','bat','genus','y','model','p','loss','train_bats','train_forests'])
S.to_csv(P/'macro_held_predictions.csv.gz',index=False,compression={'method':'gzip','mtime':0})
m=S.groupby(['split','forest','model']).agg(loss=('loss','mean'),pairs=('bat','size')).reset_index()
m.to_csv(P/'macro_forest_scores.csv',index=False)
M=m.groupby(['split','model']).agg(forests=('forest','nunique'),pairs=('pairs','sum'),loss=('loss','mean')).reset_index()
M.to_csv(P/'macro_scores.csv',index=False)
print('MACRO',q.bat.nunique(),q.forest.nunique(),len(q),int((q.count_lower+q.count_upper).sum()));print(M.to_string(index=False))
# External resource scenarios on matched three orders in Thai and Apennines, Amazon (same source protocols per order, normalized across layer).
d=pd.read_csv(P/'height_counts.csv.gz');d=d[d.layer.isin(['upper','lower'])]
oo=['Coleoptera','Hymenoptera','Lepidoptera'];d=d[d.order.isin(oo)]
d=d[(d.project.eq('Amazon')&d['rank'].eq('order'))|(~d.project.eq('Amazon')&d['rank'].eq('family'))]
# compare source-level capture ratio per order, normalized within order (different trap protocols).
a=d.groupby(['project','forest','order','layer']).agg(count=('count','sum')).reset_index()
a=a.pivot_table(index=['project','forest','order'],columns='layer',values='count',fill_value=0).reset_index()
sc=[]
for (project,forest),g in a.groupby(['project','forest']):
 r=g.set_index('order').reindex(oo)
 if r.isna().any().any() or ((r.upper+r.lower)<=0).any():continue
 for bat in W.index:
  for arm in ['generic','joint']:
   w,ret=portfolio(bat,arm,oo);sc.append([project,forest,bat,arm,ret,frac(r.upper.to_numpy(),r.lower.to_numpy(),w,'relative')])
q=pd.DataFrame(sc,columns=['project','forest','bat','arm','retained_diet_mass','hypothetical_upper_resource_share'])
q.to_csv(P/'resource_scenarios.csv.gz',index=False,compression={'method':'gzip','mtime':0})
print('SCENARIOS',q[['project','forest']].drop_duplicates().shape[0],q.bat.nunique())
